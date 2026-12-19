//! Integer host time shared by daily samplers and dated schedules.
pub(crate) const DAY_US: u64 = 86_400_000_000;

pub(crate) fn ticks(days: f64) -> u64 {
    (days * DAY_US as f64).round() as u64
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct Interval {
    pub start_us: u64,
    pub duration_us: u64,
}

impl Interval {
    // Compare dates on the host clock. Subtracting two fractional dates
    // before testing a boundary can activate a prescription one tick early.
    pub(crate) fn absolute_day(self, local_days: f64) -> f64 {
        self.start_us.saturating_add(ticks(local_days)) as f64 / DAY_US as f64
    }

    pub(crate) fn end_us(self) -> u64 {
        self.start_us.saturating_add(self.duration_us)
    }
}
