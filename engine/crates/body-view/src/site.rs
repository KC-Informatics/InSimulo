/// Resolves overlapping parent and regional envelopes without steering the
/// camera. A site is armed by an explicit dive and only wins while physically
/// inside its SDF. Never retain the choice on re-entry after leaving the site.
#[derive(Default)]
pub(crate) struct Site {
    requested: Option<usize>,
    entered: bool,
}

impl Site {
    pub fn request(&mut self, node: Option<usize>) {
        self.requested = node;
        self.entered = false;
    }

    pub fn resolve(&mut self, inside: impl FnOnce(usize) -> bool) -> Option<usize> {
        let node = self.requested?;
        if inside(node) {
            self.entered = true;
            return Some(node);
        }
        if self.entered {
            self.request(None);
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn entry_wheel_exit() {
        let mut s = Site::default();
        s.request(Some(12));
        assert_eq!(s.resolve(|_| false), None); // pending fields
        for _ in 0..3 {
            assert_eq!(s.resolve(|n| n == 12), Some(12));
        }
        assert_eq!(s.resolve(|_| false), None);
        assert_eq!(s.resolve(|_| true), None);
    }

    #[test]
    fn replacement_and_reset() {
        let mut s = Site::default();
        s.request(Some(23));
        s.request(Some(42));
        assert_eq!(s.resolve(|n| n == 42), Some(42));
        s.request(None);
        assert_eq!(s.resolve(|_| true), None);
    }
}
