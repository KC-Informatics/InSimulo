//! Navigation history (Backspace = back, Shift+Backspace = forward).
use crate::camera::CameraState;

#[derive(Default)]
pub struct NavHistory {
    back: Vec<CameraState>,
    fwd: Vec<CameraState>,
}

const MAX: usize = 100;

fn near(a: &CameraState, b: &CameraState) -> bool {
    (a.focus - b.focus).len() <= 1e-6 * a.w().min(b.w()) && (a.log_w - b.log_w).abs() < 1e-6
}

impl NavHistory {
    pub fn new() -> Self {
        Self::default()
    }
    /// Record the state we are leaving (call before a jump / fly-to). Clears the forward stack.
    pub fn push(&mut self, leaving: CameraState) {
        if self.back.last().map(|l| near(l, &leaving)).unwrap_or(false) {
            self.fwd.clear();
            return;
        }
        self.back.push(leaving);
        if self.back.len() > MAX {
            self.back.remove(0);
        }
        self.fwd.clear();
    }
    pub fn back(&mut self, current: CameraState) -> Option<CameraState> {
        let s = self.back.pop()?;
        self.fwd.push(current);
        Some(s)
    }
    pub fn forward(&mut self, current: CameraState) -> Option<CameraState> {
        let s = self.fwd.pop()?;
        self.back.push(current);
        Some(s)
    }
    pub fn can_back(&self) -> bool {
        !self.back.is_empty()
    }
    pub fn can_forward(&self) -> bool {
        !self.fwd.is_empty()
    }
    pub fn len(&self) -> (usize, usize) {
        (self.back.len(), self.fwd.len())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::v3;
    fn s(x: f64, w: f64) -> CameraState {
        CameraState::new(v3(x, 1.0, 0.0), 0.0, 0.0, w)
    }
    #[test]
    fn back_forward_round_trip() {
        let mut h = NavHistory::new();
        let (a, b, c) = (s(0.0, 3.0), s(0.1, 0.1), s(0.2, 1e-6));
        h.push(a); // leaving a to go to b
        h.push(b); // leaving b to go to c
        assert_eq!(h.back(c), Some(b));
        assert_eq!(h.back(b), Some(a));
        assert_eq!(h.back(a), None);
        assert_eq!(h.forward(a), Some(b));
        assert_eq!(h.forward(b), Some(c));
        assert_eq!(h.forward(c), None);
    }
    #[test]
    fn new_move_clears_forward_and_dedupes() {
        let mut h = NavHistory::new();
        h.push(s(0.0, 3.0));
        h.push(s(0.0, 3.0)); // duplicate ignored
        assert_eq!(h.len().0, 1);
        let cur = s(1.0, 1.0);
        h.back(cur).unwrap();
        assert!(h.can_forward());
        h.push(s(5.0, 2.0));
        assert!(!h.can_forward());
    }
    #[test]
    fn bounded() {
        let mut h = NavHistory::new();
        for i in 0..500 {
            h.push(s(i as f64, 1.0));
        }
        assert!(h.len().0 <= 100);
    }
}
