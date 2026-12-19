//! `Field::from_parts` reads the little-endian f32 file exactly as written (the bulk copy must equal value-by-value decoding,
//! including NaN payloads, signed zeros and infinities), and rejects a wrong length.
use body_core::field::Field;

fn header(shape: [i64; 3], comps: usize) -> String {
    format!(r#"{{"file":"f.bin","shape":[{},{},{}],"components":{},"origin_m":[0,0,0],"spacing_m":1.0}}"#, shape[0], shape[1], shape[2], comps)
}

#[test]
fn bytes_become_the_same_values_bit_for_bit() {
    let vals: Vec<u32> = (0..2 * 3 * 4)
        .map(|i| match i % 6 {
            0 => 0x7fc0_1234,        // a NaN with a payload
            1 => 0x8000_0000,        // -0.0
            2 => 0x7f80_0000,        // +inf
            3 => 0xff80_0000,        // -inf
            4 => (i as f32 * 0.37 - 3.0).to_bits(),
            _ => 0x0000_0001,        // the smallest denormal
        })
        .collect();
    let bytes: Vec<u8> = vals.iter().flat_map(|v| v.to_le_bytes()).collect();
    let f = Field::from_parts(&header([2, 3, 4], 1), &bytes).unwrap();
    assert_eq!(f.data.len(), vals.len());
    for (a, b) in f.data.iter().zip(&vals) {
        assert_eq!(a.to_bits(), *b);
    }
}

#[test]
fn three_component_fields_keep_their_interleaving() {
    let vals: Vec<f32> = (0..2 * 2 * 2 * 3).map(|i| i as f32).collect();
    let bytes: Vec<u8> = vals.iter().flat_map(|v| v.to_le_bytes()).collect();
    let f = Field::from_parts(&header([2, 2, 2], 3), &bytes).unwrap();
    assert_eq!(f.data, vals);
    assert_eq!(f.components(), 3);
}

#[test]
fn a_wrong_length_or_shape_is_refused() {
    assert!(Field::from_parts(&header([2, 2, 2], 1), &[0u8; 31]).is_err());
    assert!(Field::from_parts(&header([2, 2, 2], 1), &[0u8; 33]).is_err());
    assert!(Field::from_parts(&header([1, 2, 2], 1), &[0u8; 16]).is_err());
    assert!(Field::from_parts(&header([2, 2, 2], 2), &[0u8; 64]).is_err());
}
