//! Compact, sorted report output. No requests, sections or trajectories are
//! cached. Only the decimal spelling of an individual IEEE-754 word is reused.
//! Uncommon serde shapes fall back to serde_json for the enclosing section.
use serde::ser::{self, Serialize, Serializer};
use std::cell::RefCell;

type Result<T = ()> = std::result::Result<T, serde_json::Error>;
const SLOTS: usize = 16384;
const START: usize = 96 * 1024;
#[derive(Clone, Default)]
struct Decimal {
    bits: u64,
    len: u8,
    text: [u8; 24],
}
struct Encoder {
    bytes: Vec<u8>,
    decimals: Vec<Decimal>,
}

thread_local! {
    static WRITER: RefCell<Encoder> = RefCell::new(Encoder {
        bytes: Vec::new(),
        decimals: vec![Decimal::default(); SLOTS],
    });
}

fn write(f: impl FnOnce(&mut Encoder) -> Result) -> std::result::Result<String, String> {
    WRITER.with(|slot| {
        let mut out = slot
            .try_borrow_mut()
            .map_err(|_| "recursive wire serialization")?;
        out.bytes.clear();
        out.bytes.reserve(START);
        f(&mut out).map_err(|e| e.to_string())?;
        // Return the writer's allocation directly. Keep validation even
        // for the hand-written key and decimal paths.
        String::from_utf8(std::mem::take(&mut out.bytes)).map_err(|e| e.to_string())
    })
}

pub(crate) fn to_string<T: Serialize + ?Sized>(value: &T) -> std::result::Result<String, String> {
    write(|out| out.typed(value))
}

pub(super) fn response(
    body: &serde_json::Map<String, serde_json::Value>,
    items: &[&(&'static str, super::Section)],
) -> std::result::Result<String, String> {
    write(|out| {
        let mut it = items.iter().copied().peekable();
        let mut map = out.begin(b'{');
        for (k, v) in body {
            while it.peek().is_some_and(|(id, _)| *id < k.as_str()) {
                let (id, field) = it.next().unwrap();
                map.section(id, field)?;
            }
            debug_assert!(!it.peek().is_some_and(|(id, _)| *id == k.as_str()));
            map.key(k)?;
            map.out.value(v)?;
        }
        for (id, field) in it {
            map.section(id, field)?;
        }
        map.out.bytes.push(b'}');
        Ok(())
    })
}

impl Container<'_> {
    #[inline]
    fn key(&mut self, key: &str) -> Result {
        self.separate();
        self.out.string(key)?;
        self.out.bytes.push(b':');
        Ok(())
    }
    fn section(&mut self, id: &str, field: &super::Section) -> Result {
        self.key(id)?;
        if let super::Section::Evidence(_) = field {
            // This exact citation list is a build constant, never patient data.
            static SOURCES: std::sync::OnceLock<Vec<u8>> = std::sync::OnceLock::new();
            let raw = SOURCES.get_or_init(|| serde_json::to_vec(&super::evidence()).unwrap());
            self.out.bytes.extend_from_slice(raw);
            Ok(())
        } else {
            self.out.typed(field)
        }
    }
}

impl Encoder {
    fn typed<T: Serialize + ?Sized>(&mut self, v: &T) -> Result {
        let start = self.bytes.len();
        if v.serialize(&mut *self).is_err() {
            self.bytes.truncate(start);
            serde_json::to_writer(&mut self.bytes, v)?;
        }
        Ok(())
    }

    fn value(&mut self, value: &serde_json::Value) -> Result {
        use serde_json::Value;
        match value {
            Value::Object(fields) => {
                let mut map = self.begin(b'{');
                for (k, v) in fields {
                    map.key(k)?;
                    map.out.value(v)?;
                }
                map.out.bytes.push(b'}');
            }
            Value::Array(values) => {
                self.bytes.push(b'[');
                for (i, v) in values.iter().enumerate() {
                    if i > 0 {
                        self.bytes.push(b',');
                    }
                    self.value(v)?;
                }
                self.bytes.push(b']');
            }
            Value::Null => self.serialize_unit()?,
            Value::Bool(b) => self.serialize_bool(*b)?,
            Value::String(s) => self.string(s)?,
            Value::Number(n) => n.serialize(self)?,
        }
        Ok(())
    }
}

#[inline(always)]
fn escape_word(word: &[u8]) -> bool {
    // Any C0 control, quote or backslash forces the canonical slow path.
    let x = u64::from_ne_bytes(word.try_into().unwrap());
    const ONES: u64 = 0x0101010101010101;
    let quote = x ^ (34 * ONES);
    let slash = x ^ (92 * ONES);
    let flags = (x.wrapping_sub(32 * ONES) & !x)
        | (quote.wrapping_sub(ONES) & !quote)
        | (slash.wrapping_sub(ONES) & !slash);
    flags & (128 * ONES) != 0
}

#[inline]
fn escaped(s: &[u8]) -> bool {
    if s.len() < 8 {
        return s.iter().any(|&b| matches!(b, 0..=31 | b'"' | b'\\'));
    }
    let mut i = 0;
    while i + 8 < s.len() {
        if escape_word(&s[i..i + 8]) {
            return true;
        }
        i += 8;
    }
    // One overlapping load covers the tail of most field names.
    escape_word(&s[s.len() - 8..])
}

impl Encoder {
    #[inline(always)]
    fn string(&mut self, s: &str) -> Result {
        if escaped(s.as_bytes()) {
            return serde_json::to_writer(&mut self.bytes, s);
        }
        let n = s.len();
        self.bytes.reserve(n.max(16) + 2);
        self.bytes.push(b'"');
        // Short identifiers dominate. Avoid a variable-length WASM bulk
        // copy for these; overlap the last word for non-multiples of 8.
        let src = s.as_bytes();
        if (8..=16).contains(&n) {
            let start = self.bytes.len();
            self.bytes.extend_from_slice(&src[..8]);
            self.bytes.extend_from_slice(&src[n - 8..]);
            if n < 16 {
                self.bytes[start + n - 8..start + n].copy_from_slice(&src[n - 8..]);
                self.bytes.truncate(start + n);
            }
        } else {
            self.bytes.extend_from_slice(src);
        }
        self.bytes.push(b'"');
        Ok(())
    }

    fn format(item: &mut Decimal, bits: u64) -> Result {
        let mut dst = item.text.as_mut_slice();
        item.len = 0;
        serde_json::to_writer(&mut dst, &f64::from_bits(bits))?;
        item.len = (24 - dst.len()) as u8;
        item.bits = bits;
        Ok(())
    }

    #[inline(always)]
    fn number(&mut self, v: f64) -> Result {
        let bits = v.to_bits();
        if bits == 0 || bits == 1f64.to_bits() {
            self.bytes
                .extend_from_slice(if bits == 0 { b"0.0" } else { b"1.0" });
            return Ok(());
        }
        let index = (bits.wrapping_mul(0x9e3779b97f4a7c15) >> (64 - SLOTS.ilog2())) as usize;
        let item = &mut self.decimals[index];
        if item.bits != bits || item.len == 0 {
            Self::format(item, bits)?;
        }
        // Fixed-size stores instead of a bulk memory.copy for every number.
        let end = self.bytes.len() + item.len as usize;
        self.bytes.extend_from_slice(&item.text);
        self.bytes.truncate(end);
        Ok(())
    }

    #[inline]
    fn begin(&mut self, bracket: u8) -> Container<'_> {
        self.bytes.push(bracket);
        Container {
            out: self,
            comma: false,
        }
    }
}

// Reports are derived structs, string-keyed maps, sequences and primitives.
// Delegate uncommon scalar spellings, including signed integers, to serde_json.
struct Container<'a> {
    out: &'a mut Encoder,
    comma: bool,
}
impl Container<'_> {
    #[inline]
    fn separate(&mut self) {
        if self.comma {
            self.out.bytes.push(b',');
        }
        self.comma = true;
    }
    #[inline]
    fn item<T: Serialize + ?Sized>(&mut self, v: &T) -> Result {
        self.separate();
        v.serialize(&mut *self.out)
    }
}

fn unsupported() -> serde_json::Error {
    ser::Error::custom("use standard JSON encoding")
}

macro_rules! scalar {
    ($($method:ident : $type:ty),*) => {$(
        fn $method(self, v: $type) -> Result { serde_json::to_writer(&mut self.bytes, &v) }
    )*}
}
impl<'a> Serializer for &'a mut Encoder {
    type Ok = ();
    type Error = serde_json::Error;
    type SerializeSeq = Container<'a>;
    type SerializeTuple = Container<'a>;
    type SerializeTupleStruct = Container<'a>;
    type SerializeMap = Container<'a>;
    type SerializeStruct = Container<'a>;
    type SerializeTupleVariant = ser::Impossible<(), Self::Error>;
    type SerializeStructVariant = ser::Impossible<(), Self::Error>;

    scalar!(serialize_i8:i8, serialize_i16:i16, serialize_i32:i32, serialize_i64:i64, serialize_i128:i128,
        serialize_u8:u8, serialize_u16:u16, serialize_u32:u32, serialize_u64:u64, serialize_u128:u128,
        serialize_f32:f32, serialize_char:char, serialize_bytes:&[u8]);
    #[inline(always)]
    fn serialize_f64(self, v: f64) -> Result {
        self.number(v)
    }
    fn serialize_str(self, v: &str) -> Result {
        self.string(v)
    }
    fn serialize_bool(self, v: bool) -> Result {
        self.bytes
            .extend_from_slice(if v { b"true" } else { b"false" });
        Ok(())
    }
    fn serialize_unit(self) -> Result {
        self.bytes.extend_from_slice(b"null");
        Ok(())
    }
    fn serialize_none(self) -> Result {
        self.serialize_unit()
    }
    fn serialize_unit_struct(self, _: &'static str) -> Result {
        self.serialize_unit()
    }
    fn serialize_unit_variant(self, _: &'static str, _: u32, name: &'static str) -> Result {
        self.string(name)
    }
    fn serialize_some<T: Serialize + ?Sized>(self, v: &T) -> Result {
        v.serialize(self)
    }
    fn serialize_newtype_struct<T: Serialize + ?Sized>(self, _: &'static str, v: &T) -> Result {
        v.serialize(self)
    }
    fn serialize_newtype_variant<T: Serialize + ?Sized>(
        self,
        _: &'static str,
        _: u32,
        _: &'static str,
        _: &T,
    ) -> Result {
        Err(unsupported())
    }
    fn serialize_tuple_variant(
        self,
        _: &'static str,
        _: u32,
        _: &'static str,
        _: usize,
    ) -> Result<Self::SerializeTupleVariant> {
        Err(unsupported())
    }
    fn serialize_struct_variant(
        self,
        _: &'static str,
        _: u32,
        _: &'static str,
        _: usize,
    ) -> Result<Self::SerializeStructVariant> {
        Err(unsupported())
    }
    fn serialize_map(self, _: Option<usize>) -> Result<Self::SerializeMap> {
        Ok(self.begin(b'{'))
    }
    fn serialize_struct(self, _: &'static str, _: usize) -> Result<Self::SerializeStruct> {
        Ok(self.begin(b'{'))
    }
    fn serialize_seq(self, _: Option<usize>) -> Result<Self::SerializeSeq> {
        Ok(self.begin(b'['))
    }
    fn serialize_tuple(self, _: usize) -> Result<Self::SerializeTuple> {
        Ok(self.begin(b'['))
    }
    fn serialize_tuple_struct(
        self,
        _: &'static str,
        _: usize,
    ) -> Result<Self::SerializeTupleStruct> {
        Ok(self.begin(b'['))
    }
}

macro_rules! sequence {
    ($trait:ident, $method:ident) => {
        impl ser::$trait for Container<'_> {
            type Ok = ();
            type Error = serde_json::Error;
            fn $method<T: Serialize + ?Sized>(&mut self, v: &T) -> Result {
                self.item(v)
            }
            fn end(self) -> Result {
                self.out.bytes.push(b']');
                Ok(())
            }
        }
    };
}
sequence!(SerializeSeq, serialize_element);
sequence!(SerializeTuple, serialize_element);
sequence!(SerializeTupleStruct, serialize_field);

impl ser::SerializeMap for Container<'_> {
    type Ok = ();
    type Error = serde_json::Error;
    fn serialize_key<T: Serialize + ?Sized>(&mut self, key: &T) -> Result {
        self.separate();
        let start = self.out.bytes.len();
        key.serialize(&mut *self.out)?;
        if self.out.bytes.get(start) != Some(&b'"') {
            return Err(unsupported());
        }
        self.out.bytes.push(b':');
        Ok(())
    }
    fn serialize_value<T: Serialize + ?Sized>(&mut self, v: &T) -> Result {
        v.serialize(&mut *self.out)
    }
    fn end(self) -> Result {
        self.out.bytes.push(b'}');
        Ok(())
    }
}
impl ser::SerializeStruct for Container<'_> {
    type Ok = ();
    type Error = serde_json::Error;
    #[inline(always)]
    fn serialize_field<T: Serialize + ?Sized>(&mut self, key: &'static str, v: &T) -> Result {
        // Inlining lets LLVM see the literal key length and contents.
        self.separate();
        self.out.string(key)?;
        self.out.bytes.push(b':');
        v.serialize(&mut *self.out)
    }
    fn end(self) -> Result {
        self.out.bytes.push(b'}');
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn compare<T: Serialize>(value: &T) {
        assert_eq!(
            to_string(value).unwrap(),
            serde_json::to_string(value).unwrap()
        );
    }

    #[test]
    fn scalar_and_map_compatibility() {
        let text: Vec<_> = (0..=127)
            .flat_map(|b: u8| {
                (0..17).map(move |offset| {
                    format!("{}{}é😺 abcdefghijklmnop", "x".repeat(offset), b as char)
                })
            })
            .collect();
        compare(&text);
        compare(&(
            None::<usize>,
            true,
            false,
            0.0,
            -0.0,
            f64::MAX,
            f64::MIN_POSITIVE,
            f64::NAN,
            f64::INFINITY,
            1e-7,
            1e18,
            i64::MIN,
            u64::MAX,
        ));
        compare(&std::collections::BTreeMap::from([(1, "key fallback")]));
        let mut x = 0xabcde123456789ffu64;
        let words: Vec<_> = (0..25000)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                f64::from_bits(x)
            })
            .collect();
        compare(&words);
        compare(&words);
    }
}
