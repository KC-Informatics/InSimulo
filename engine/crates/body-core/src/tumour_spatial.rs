//! An illustrative representative tumour microdomain. The clone engine alone
//! owns patient-wide cell counts. This module evolves diffusion distance and
//! vessel access, not a second tumour burden. Quasi-steady shell transport is
//! much faster than structural change. See the output for evidence limits.
use crate::functional_regulation::Mixture;
use crate::pk_barrier::DrugPkPdResult;
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};

const N: usize = 20;
type Field = [f64; N];
const DAY: u64 = 86_400_000_000;
const ZERO: Field = [0.; N];

#[derive(Clone, Copy, Debug, Deserialize, Serialize, PartialEq)]
#[serde(default, deny_unknown_fields)]
pub struct Input {
    pub initial_radius_um: f64,
    /// Additional matched-drug exposure perturbation. The actual input
    /// already includes systemic PK, including any PGx or DDI effects.
    pub exposure_scale: f64,
    /// Fractional interstitial pressure head. Zero is the drainage control.
    pub ifp_scale: f64,
    pub angiogenic_capacity: f64,
    pub drug_diffusivity_um2_s: f64,
    pub cd8_supply_rel: f64,
    pub oxygen_extraction_rel: f64,
    pub chemotaxis_rel: f64,
    pub stromal_barrier: f64,
}
impl Default for Input {
    fn default() -> Self {
        Self {
            initial_radius_um: 380.,
            exposure_scale: 1.,
            ifp_scale: 1.,
            angiogenic_capacity: 1.,
            drug_diffusivity_um2_s: 65.,
            cd8_supply_rel: 1.,
            oxygen_extraction_rel: 1.,
            chemotaxis_rel: 1.,
            stromal_barrier: 0.3,
        }
    }
}
impl Input {
    pub fn check(&self) -> Result<(), String> {
        for (k, v, a, b) in [
            ("initial_radius_um", self.initial_radius_um, 30., 1000.),
            ("exposure_scale", self.exposure_scale, 0., 10.),
            ("ifp_scale", self.ifp_scale, 0., 1.),
            ("angiogenic_capacity", self.angiogenic_capacity, 0., 1.),
            (
                "drug_diffusivity_um2_s",
                self.drug_diffusivity_um2_s,
                1.,
                1000.,
            ),
            ("cd8_supply_rel", self.cd8_supply_rel, 0., 2.),
            ("chemotaxis_rel", self.chemotaxis_rel, 0., 2.),
            ("stromal_barrier", self.stromal_barrier, 0., 1.),
            ("oxygen_extraction_rel", self.oxygen_extraction_rel, 0.1, 2.),
        ] {
            if !(a..=b).contains(&v) {
                return Err(format!("tumour_spatial.{k} outside [{a},{b}]"));
            }
        }
        Ok(())
    }
}

// Scaled integer day anchors survive JSON, including JS's 53-bit integer bound.
// Fractional observations interpolate from the last whole-day anchor. Exposure
// changes alter current fields immediately and the front at the next boundary.
#[derive(Serialize, Deserialize, Debug, Clone, Copy)]
#[serde(deny_unknown_fields)]
pub struct Memory {
    marker: crate::functional_regulation::Marker,
    r_nano_um: i64,
    vascular_ppt: i64,
    phase_us: u64,
    dr_nano_um: i64,
    dv_ppt: i64,
    drug_age_us: Option<u64>,
    pd_age_us: Option<u64>,
    // Matched unperturbed front. Store both endpoints and both daily
    // slopes so a fractional replay cannot resample a later environment.
    #[serde(default)]
    reference: Option<[i64; 4]>,
    // Conditional log fitness, fixed at the whole-day anchor. An old
    // checkpoint has no selection history until its next full day.
    #[serde(default)]
    fitness: Fixed,
    #[serde(default)]
    fitness_step: Fixed,
    #[serde(default)]
    contrast: [i64; CLONES],
}
impl Memory {
    pub fn validate(&self, marker: crate::functional_regulation::Marker) -> Result<(), String> {
        if let Some([r, v, dr, dv]) = self.reference {
            if !(10_000_000_000..=2_000_000_000_000).contains(&r)
                || !(0..=1_000_000_000_000).contains(&v)
                || dr.unsigned_abs() > 100_000_000_000
                || dv.unsigned_abs() > 200_000_000_000
                || (self.phase_us == 0 && (dr != 0 || dv != 0))
            {
                return Err("invalid reference tumour domain".into());
            }
        }
        if self
            .fitness
            .iter()
            .flatten()
            .any(|n| n.unsigned_abs() > 2_000_000_000_000)
            || self
                .fitness_step
                .iter()
                .flatten()
                .chain(&self.contrast)
                .any(|n| n.unsigned_abs() > 200_000_000_000 || (self.phase_us == 0 && *n != 0))
            || marker != self.marker
            || !(10_000_000_000..=2_000_000_000_000).contains(&self.r_nano_um)
            || !(0..=1_000_000_000_000).contains(&self.vascular_ppt)
            || self.phase_us >= DAY
            || self.dr_nano_um.unsigned_abs() > 100_000_000_000
            || self.dv_ppt.unsigned_abs() > 200_000_000_000
            || [self.drug_age_us, self.pd_age_us]
                .into_iter()
                .flatten()
                .any(|x| x > 500 * DAY)
            || (self.phase_us == 0 && (self.dr_nano_um != 0 || self.dv_ppt != 0))
        {
            return Err("invalid tumour_spatial checkpoint".into());
        }
        Ok(())
    }
    fn state(self) -> (f64, f64) {
        let t = self.phase_us as f64 / DAY as f64;
        (
            ((self.r_nano_um as f64 + t * self.dr_nano_um as f64) * 1e-9).clamp(10., 2000.),
            ((self.vascular_ppt as f64 + t * self.dv_ppt as f64) * 1e-12).clamp(0., 1.),
        )
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Exposure {
    plasma: f64,
    auc_fold: f64,
    kp: f64,
    ic50: f64,
    start: f64,
    origin_us: u64,
}
impl Exposure {
    pub(super) fn from_pk_at(pk: &DrugPkPdResult, start: f64, origin_us: u64) -> Self {
        Self { origin_us, ..Self::from_pk(pk, start) }
    }
    pub fn from_pk(pk: &DrugPkPdResult, start: f64) -> Self {
        Self {
            plasma: pk.cu_plasma_um,
            auc_fold: pk.unbound_auc_fold,
            kp: pk.kp_uu_organ,
            ic50: pk.ic50_um,
            start,
            origin_us: 0,
        }
    }
    fn age(self, t: u64, prior: Option<u64>) -> Option<u64> {
        if self.plasma <= 0. {
            return None;
        }
        if self.start > 0. {
            (self.origin_us + t).checked_sub((self.start * DAY as f64).round() as u64)
        } else {
            prior.map(|x| x + t)
        }
        .map(|x| x.min(500 * DAY))
    }
    fn at(self, t: u64, prior: Option<u64>, tau: f64) -> f64 {
        if self.plasma <= 0. || self.origin_us + t < (self.start * DAY as f64).round() as u64 {
            return 0.;
        }
        let response = self
            .age(t, prior)
            .map_or(1., |d| -(-(d as f64) / (DAY as f64 * tau)).exp_m1());
        self.plasma * response
    }
}

#[derive(Clone, Copy)]
pub struct Host {
    pub po2: f64,
    pub glucose: f64,
    pub cd8: f64,
    pub efficacy: f64,
    pub matched: Exposure,
    pub pd1: Exposure,
}

struct Grid {
    volume: Field, // normalized shell volumes, sum = 1
    face: Field,   // 3 r² / (dr R³) at outer faces, per µm²
}
impl Grid {
    fn new(r: f64) -> Self {
        let n = N as f64;
        Self {
            volume: std::array::from_fn(|i| (3 * i * i + 3 * i + 1) as f64 / n.powi(3)),
            face: std::array::from_fn(|i| {
                3. * ((i + 1) as f64).powi(2) / (n * r * r) * if i + 1 == N { 2. } else { 1. }
            }),
        }
    }
    fn mean(&self, x: &Field) -> f64 {
        self.volume.iter().zip(x).map(|(v, y)| v * y).sum()
    }
    // Finite-volume steady reaction-diffusion. Zero central flux, half-cell
    // Dirichlet rim; one shared flux per internal face cancels in the balance.
    // k and vascular exchange are first-order /s. Concentrations in native units.
    #[inline(always)]
    fn solve(&self, d: f64, rim: f64, k: Field, source: Field, vessel: Field) -> Solution {
        self.transport(d, rim, k, source, vessel, ZERO)
    }
    fn transport(
        &self,
        d: f64,
        rim: f64,
        k: Field,
        source: Field,
        vessel: Field,
        adv: Field,
    ) -> Solution {
        let mut x = ZERO;
        let mut c = ZERO;
        let mut lo = 0.;
        for i in 0..N {
            let hi = d * self.face[i];
            let v = self.volume[i];
            let diag = lo + hi + adv[i] + v * (k[i] + vessel[i]);
            let lower = lo + if i > 0 { adv[i - 1] } else { 0. };
            let rhs = v * (source[i] + rim * vessel[i]) + if i + 1 == N { hi * rim } else { 0. };
            let pivot = diag - if i > 0 { lower * c[i - 1] } else { 0. };
            x[i] = (rhs + if i > 0 { lower * x[i - 1] } else { 0. }) / pivot;
            c[i] = hi / pivot;
            lo = hi;
        }
        for i in (0..N - 1).rev() {
            x[i] += c[i] * x[i + 1];
        }
        let surface = lo * (rim - x[N - 1]) - adv[N - 1] * x[N - 1];
        let supply = self.mean(&std::array::from_fn(|i| {
            source[i] + vessel[i] * (rim - x[i])
        }));
        let sink = self.mean(&std::array::from_fn(|i| k[i] * x[i]));
        Solution {
            x,
            surface,
            supply,
            sink,
        }
    }
}
struct Solution {
    x: Field,
    surface: f64,
    supply: f64,
    sink: f64,
}
impl Solution {
    fn ledger(&self) -> Value {
        json!({"rim_in":self.surface,"internal_net":self.supply,"consumed":self.sink,
            "residual":self.surface+self.supply-self.sink})
    }
}
fn ratio(x: f64, k: f64) -> f64 {
    if x > 0. {
        x / (x + k)
    } else {
        0.
    }
}
fn gradient(f: impl Fn(usize) -> f64) -> Field {
    std::array::from_fn(f)
}
struct Patch {
    o: Solution,
    g: Solution,
    lac: Solution,
    drug: Delivery,
    cd8: Solution,
    hif: Field,
    dead: Field,
    slow: Field,
    immune: Field,
    occ: Field,
    sprout: f64,
    dr: f64,
    dv: f64,
}
// Saturating consumption (1572910, 24430128). Set the zero-order
// scale via the illustrative slab diffusion length L=150 um at 40 mmHg.
// This is a transfer assumption, not a measured tumour OCR.
// Newton tangents starting at zero approach the positive solution from below.
const KM: f64 = 1.5;
const VMAX: f64 = 2. * 1800. * 40. / (150. * 150.);
fn oxygen(grid: &Grid, rim: f64, vessel: Field, activity: f64) -> Solution {
    let vmax = VMAX * activity;
    let mut x = ZERO;
    let mut change = 0.;
    for _ in 0..18 {
        let slope = gradient(|i| vmax * KM / (KM + x[i]).powi(2));
        let offset = gradient(|i| -vmax * ratio(x[i], KM).powi(2));
        let next = grid.solve(1800., rim, slope, offset, vessel).x;
        change = 0.;
        for i in 0..N {
            change = f64::max(change, (x[i] - next[i]).abs());
        }
        x = next;
        if change < 1e-10 {
            break;
        }
    }
    debug_assert!(change < 1e-6);
    Solution {
        x,
        surface: 1800. * grid.face[N - 1] * (rim - x[N - 1]),
        supply: grid.mean(&gradient(|i| vessel[i] * (rim - x[i]))),
        sink: grid.mean(&gradient(|i| vmax * ratio(x[i], KM))),
    }
}
// Screened spherical Darcy flow, following the pressure mechanism in
// PMID 2646512. The 15 mmHg driving head, 250 µm screening length and
// 1 µm²/(mmHg s) permeability are illustrative, not measured by cancer.
// Necrotic cores reduce drainage. p=0 at the external boundary, dp/dr=0
// at the centre. Upwind outward flux and central diffusion share faces.
const HEAD: f64 = 15.;
struct Delivery {
    pressure: Field,
    outward: Field,
    uptake: Field,
    vmax: Field,
    km: f64,
    flux: Solution,
}
fn delivery(
    grid: &Grid,
    r: f64,
    p: Input,
    rim: f64,
    vessel: Field,
    dead: Field,
    ic50: f64,
) -> Delivery {
    let dr = r / N as f64;
    let alpha = r / 250. * (1. + grid.mean(&dead));
    let pressure = gradient(|i| {
        let x = (i as f64 + 0.5) / N as f64;
        HEAD * p.ifp_scale * (1. - (alpha * x).sinh() / (x * alpha.sinh()))
    });
    let outward = gradient(|i| {
        let next = if i + 1 < N { pressure[i + 1] } else { 0. };
        let distance = if i + 1 < N { dr } else { dr * 0.5 };
        (pressure[i] - next) / distance
    });
    let adv = gradient(|i| outward[i] * 3. * ((i + 1) as f64 / N as f64).powi(2) / r);
    let vessel = gradient(|i| 0.01 * vessel[i] * (1. - pressure[i] / HEAD));
    // Retain the low-concentration 0.006/s clearance. Binding affinity
    // is a concentration scale proxy in the absence of transporter Km.
    let km = if ic50 > 0. { ic50 } else { 1. };
    let vmax = gradient(|i| 0.006 * km * (1. - dead[i]));
    let d = p.drug_diffusivity_um2_s;
    let mut x = ZERO;
    if rim > 0. {
        for _ in 0..24 {
            let slope = gradient(|i| vmax[i] * km / (km + x[i]).powi(2));
            let source = gradient(|i| -vmax[i] * ratio(x[i], km).powi(2));
            let next = grid.transport(d, rim, slope, source, vessel, adv).x;
            let change = next
                .iter()
                .zip(x)
                .fold(0_f64, |e, (a, b)| e.max((a - b).abs()));
            x = next;
            if change <= 1e-13 * (1. + rim) {
                break;
            }
        }
    }
    let uptake = gradient(|i| vmax[i] * ratio(x[i], km));
    let flux = Solution {
        x,
        surface: d * grid.face[N - 1] * (rim - x[N - 1]) - adv[N - 1] * x[N - 1],
        supply: grid.mean(&gradient(|i| vessel[i] * (rim - x[i]))),
        sink: grid.mean(&uptake),
    };
    Delivery {
        pressure,
        outward,
        uptake,
        vmax,
        km,
        flux,
    }
}

// Local lineage order is identical to the six primary clone records.
// Cost in oxygenated tissue trades off against preservation of cycling
// in hypoxia. These phenotype coefficients are sensitivity assumptions.
const CLONES: usize = 6;
type Rates = [f64; CLONES];
type Profiles = [[f64; N]; CLONES];
type Fixed = [[i64; N]; CLONES];
fn clone_rates(p: &Patch, r: f64, intrinsic: f64) -> Profiles {
    let sensitive = [1., 0.05, 0.92, 0.55, 0.95, 0.05];
    let immune = [1., 0.90, 0.08, 0.75, 0.70, 0.10];
    let hypoxia = [0., 0.25, 0., 0.65, 0., 0.45];
    let cost = [0., 0.10, 0.05, 0.035, 0.07, 0.135];
    std::array::from_fn(|j| {
        gradient(|i| {
            let cycling = 1. - p.slow[i] * (1. - hypoxia[j]);
            let division =
                0.026 * (1. - cost[j]) * cycling * ratio(p.g.x[i], 0.6) * (1. - r / 2000.);
            // The same repair background applies to each lineage. HIF
            // adaptation couples retained cycling with reduced cytotoxic
            // sensitivity. Neither changes extracellular concentration.
            let kill = p.occ[i] * cycling * intrinsic * sensitive[j] * (1. - hypoxia[j] * p.hif[i]);
            let death = 0.052 * (kill + (1. - kill) * immune[j] * p.immune[i]);
            (1. - p.dead[i]) * (division - death) - 0.048 * p.dead[i]
        })
    })
}
#[inline(always)]
fn solve(r: f64, v: f64, p: Input, h: &Host, drug: f64, anti: f64, intrinsic: f64) -> Patch {
    let grid = Grid::new(r);
    let radial = gradient(|i| (i as f64 + 0.5) / N as f64);
    // Capillary access falls inwards. The vascular inlet is the same as the
    // rim, so conservative exchange can only supply a depleted compartment.
    let vessel = gradient(|i| v * radial[i].powi(3));
    let o = oxygen(&grid, 0.40 * h.po2, vessel, p.oxygen_extraction_rel);
    let hif = gradient(|i| 1. / (1. + (o.x[i] / 10.).powi(3)));
    let glucose_sink = gradient(|i| 0.004 * (1. + hif[i]) * ratio(o.x[i], 0.5));
    let g = grid.solve(
        300.,
        h.glucose,
        glucose_sink,
        ZERO,
        gradient(|i| 0.02 * vessel[i]),
    );
    // Anaerobic yield bound: at most two lactate per glucose. Excess over
    // circulating background can diffuse back out or be cleared locally.
    let lac = grid.solve(
        450.,
        0.,
        gradient(|i| 0.002 + 0.01 * vessel[i]),
        gradient(|i| 2. * glucose_sink[i] * g.x[i] * (0.08 + 0.92 * hif[i])),
        ZERO,
    );
    let dead = gradient(|i| {
        let severe = 1. / (1. + (o.x[i] / 2.).powi(4));
        1. - (1. - severe) * ratio(g.x[i].powi(3), 0.25_f64.powi(3))
    });
    let slow = gradient(|i| 0.8 * hif[i] * ratio(g.x[i], 0.4));
    let drug = delivery(
        &grid,
        r,
        p,
        drug * h.matched.kp,
        vessel,
        dead,
        h.matched.ic50,
    );
    let occ = gradient(|i| ratio(drug.flux.x[i], h.matched.ic50));
    // Peripheral checkpoint relief, distinct from delivery of a small
    // molecule to parenchyma. Hypoxic exclusion persists despite blockade.
    let cp = ratio(anti, h.pd1.ic50);
    // Slotboom variable y=n exp(-chi C): chemotactic drift up the
    // viable-cell chemokine gradient, with zero net flux at the origin.
    // Hypoxia/lactate and the outer stromal layer reduce face mobility.
    let attract = gradient(|i| {
        let c = (1. - dead[i]) * (1. - radial[i].powi(2));
        (p.chemotaxis_rel * c).exp()
    });
    let mobility = gradient(|i| {
        0.45 * attract[i]
            / ((1. + hif[i] + 0.5 * lac.x[i]) * (1. + 4. * p.stromal_barrier * radial[i].powi(6)))
    });
    let mut traffic = Grid::new(r);
    for i in 0..N {
        let a = mobility[i];
        let b = mobility[(i + 1).min(N - 1)];
        traffic.face[i] *= 2. * a * b / (a + b);
    }
    let mut cd8 = traffic.solve(
        1.,
        p.cd8_supply_rel * h.cd8 * (1. + 0.35 * cp),
        gradient(|i| attract[i] * 0.000018 * (1. + 3. * hif[i] + lac.x[i]) * (1. - 0.32 * cp)),
        ZERO,
        ZERO,
    );
    for (x, a) in cd8.x.iter_mut().zip(attract) {
        *x *= a;
    }
    let immune = gradient(|i| {
        ratio(cd8.x[i], 0.65) * h.efficacy * (0.45 + 0.55 * cp) * (1. - 0.65 * hif[i])
            / (1. + lac.x[i] / 2.)
    });
    // HIF-driven sprouting in the viable zone only. Capillary maturation
    // takes days and can regress as the diffusion path shortens.
    // Only excess over normal perivascular HIF stimulates sprouting.
    let basal = 1. / (1. + 4_f64.powi(3));
    let hypoxic = grid.mean(&gradient(|i| (hif[i] - basal).max(0.) * (1. - dead[i])));
    let sprout = p.angiogenic_capacity * ratio(hypoxic * hypoxic, 0.08 * 0.08);
    let dv = (sprout - v) / 10.;
    // Representative cluster front: dR = R/3 * dV/V. Debris clearance
    // offsets growth; immune and drug survival overlap without a second kill.
    let growth = grid.mean(&gradient(|i| {
        let cycling = 1. - slow[i];
        let cytotoxic = occ[i] * cycling * intrinsic;
        let pressure = cytotoxic + (1. - cytotoxic) * immune[i];
        (1. - dead[i])
            * (0.026 * cycling * ratio(g.x[i], 0.6) * (1. - r / 2000.) - 0.052 * pressure)
            - 0.048 * dead[i]
    }));
    Patch {
        o,
        g,
        lac,
        drug,
        cd8,
        hif,
        dead,
        slow,
        immune,
        occ,
        sprout,
        dr: r * growth / 3.,
        dv,
    }
}

// Adjacent scrubs and paired interventions often share the same prefix.
// Memoize only local daily rates, never the patient trajectory,
// clock, cell counts or reported fields. Every solve input is keyed by bits.
// Eviction simply recomputes the same finite-volume solution.
#[derive(Clone, Copy)]
struct Daily {
    front: [i64; 2],
    mean: Rates,
    profile: Profiles,
}

fn daily_rates(r: f64, v: f64, p: Input, h: &Host, drug: f64, anti: f64, intrinsic: f64) -> Daily {
    type Cache = std::collections::BTreeMap<[u64; 25], Daily>;
    thread_local! {
        static RECENT: std::cell::RefCell<Cache> = const { std::cell::RefCell::new(Cache::new()) };
    }
    let key = [
        r,
        v,
        drug,
        anti,
        intrinsic,
        p.chemotaxis_rel,
        p.ifp_scale,
        p.stromal_barrier,
        p.initial_radius_um,
        p.angiogenic_capacity,
        p.drug_diffusivity_um2_s,
        p.cd8_supply_rel,
        p.oxygen_extraction_rel,
        h.po2,
        h.glucose,
        h.cd8,
        h.efficacy,
        h.matched.plasma,
        h.matched.kp,
        h.matched.ic50,
        h.matched.start,
        h.pd1.plasma,
        h.pd1.kp,
        h.pd1.ic50,
        h.pd1.start,
    ]
    .map(f64::to_bits);
    RECENT.with(|recent| {
        let mut rates = recent.borrow_mut();
        if let Some(&hit) = rates.get(&key) {
            return hit;
        }
        let patch = solve(r, v, p, h, drug, anti, intrinsic);
        let profile = clone_rates(&patch, r, intrinsic);
        let grid = Grid::new(r);
        let increments = Daily {
            front: [
                (patch.dr * 1e9).round() as i64,
                (patch.dv * 1e12).round() as i64,
            ],
            mean: std::array::from_fn(|j| grid.mean(&profile[j])),
            profile,
        };
        if rates.len() >= 1024 {
            rates.clear();
        }
        rates.insert(key, increments);
        increments
    })
}

// Cumulative rounding partitions each real lineage once. No fractional
// remnants, fabricated total for an unseeded tumour or live cells in an
// excluded shell. Local necrotic volume is not another death count.
fn allocate(n: u64, weights: Field) -> [u64; N] {
    let mut left = n;
    let mut cumulative = 0.;
    let total: f64 = weights.iter().sum();
    std::array::from_fn(|i| {
        cumulative += weights[i];
        let next = if i + 1 == N {
            0
        } else {
            n.saturating_sub((n as f64 * cumulative / total).round() as u64)
                .min(left)
        };
        let here = left - next;
        left = next;
        here
    })
}

// The regulatory owner reports eight mutually exclusive WT stocks. Lay
// the four core stocks from the centre out, and the four rim stocks from
// the outside in. Conditional cumulative rounding never exceeds a shell's
// remaining WT capacity. Both marginals are therefore exact, even at n=1.
fn locate_states(wt: &[u64; N], stocks: &Value) -> Result<[[u64; 8]; N], String> {
    let mut space = *wt;
    let mut out = [[0; 8]; N];
    for block in [4, 0] {
        let mut counts = [0u64; 4];
        for (j, x) in counts.iter_mut().enumerate() {
            *x = stocks[block + j]
                .as_u64()
                .ok_or("missing WT regulatory count")?;
        }
        let mut remaining = counts.iter().sum::<u64>();
        let mut slots = [0; N];
        for i in 0..N {
            slots[i] = remaining.min(space[i]);
            remaining -= slots[i];
            space[i] -= slots[i];
        }
        if remaining != 0 {
            return Err("WT regulatory counts exceed clone stock".into());
        }
        for (j, count) in counts.into_iter().enumerate() {
            if count == 0 {
                continue;
            }
            let total = slots.iter().sum::<u64>() as u128;
            let mut cumulative = 0u128;
            let mut used = 0;
            for i in 0..N {
                cumulative += slots[i] as u128;
                let next = ((cumulative * count as u128 + total / 2) / total) as u64;
                let placed = next - used;
                slots[i] -= placed;
                out[i][block + j] = placed;
                used = next;
            }
        }
    }
    if space.iter().any(|&x| x != 0) {
        return Err("unallocated WT cells".into());
    }
    Ok(out)
}

impl Memory {
    fn initial(marker: crate::functional_regulation::Marker, p: Input) -> Self {
        Self {
            marker,
            r_nano_um: (p.initial_radius_um * 1e9).round() as i64,
            vascular_ppt: 0,
            phase_us: 0,
            dr_nano_um: 0,
            dv_ppt: 0,
            drug_age_us: None,
            pd_age_us: None,
            reference: Some([380_000_000_000, 0, 0, 0]),
            fitness: [[0; N]; CLONES],
            fitness_step: [[0; N]; CLONES],
            contrast: [0; CLONES],
        }
    }
    // A daily front velocity is held to the next calendar boundary, including
    // through a partial save. Readout fields respond immediately to a fork.
    fn advance(
        &mut self,
        dt: u64,
        p: Input,
        h: &Host,
        course: crate::functional_regulation::Course,
        mut growth_host: impl FnMut(u64, Host) -> Result<Host, String>,
    ) -> Result<Vec<Rates>, String> {
        let mut reference = self.reference.unwrap_or([
            self.r_nano_um,
            self.vascular_ppt,
            self.dr_nano_um,
            self.dv_ppt,
        ]);
        let mut deltas = Vec::with_capacity((dt / DAY + 2) as usize);
        let mut t = 0;
        while t < dt {
            if self.phase_us == 0 {
                let h = &growth_host(t, *h)?;
                let (r, v) = self.state();
                let systemic = h.matched.at(t, self.drug_age_us, 4.);
                let drug = systemic * p.exposure_scale;
                // PK already applied the free AUC ratio. Remove it only
                // in the matched comparator, retaining dose and onset.
                let reference_drug = if h.matched.auc_fold > 0. {
                    systemic / h.matched.auc_fold
                } else {
                    systemic
                };
                let anti = h.pd1.at(t, self.pd_age_us, 7.);
                let intrinsic = course.state(t as f64 / DAY as f64).intrinsic_response();
                let local = daily_rates(r, v, p, h, drug, anti, intrinsic);
                [self.dr_nano_um, self.dv_ppt] = local.front;
                let matched = if p == Input::default()
                    && drug == reference_drug
                    && h.po2 == 95.
                    && h.cd8 == 1.
                    && h.efficacy == 1.
                    && self.r_nano_um == reference[0]
                    && self.vascular_ppt == reference[1]
                {
                    local
                } else {
                    daily_rates(
                        reference[0] as f64 * 1e-9,
                        reference[1] as f64 * 1e-12,
                        Input::default(),
                        &Host {
                            po2: 95.,
                            cd8: 1.,
                            efficacy: 1.,
                            ..*h
                        },
                        reference_drug,
                        anti,
                        intrinsic,
                    )
                };
                [reference[2], reference[3]] = matched.front;
                // Each lineage sees its own volume-weighted hazard
                // contrast. At the unperturbed healthy boundary all are
                // exactly zero, preserving the original stochastic draws.
                self.contrast = std::array::from_fn(|j| {
                    ((local.mean[j] - matched.mean[j]) * 1e12).round() as i64
                });
                // Within a lineage, log-density changes by local excess
                // fitness. Relax redistribution on a 14-day mixing time.
                let mixing = 14_f64;
                self.fitness_step = std::array::from_fn(|j| {
                    std::array::from_fn(|i| {
                        let change = (local.profile[j][i] - local.mean[j]) * mixing;
                        ((change * 1e12 - self.fitness[j][i] as f64) * -(-1. / mixing).exp_m1())
                            .round() as i64
                    })
                });
            }
            deltas.push(self.contrast.map(|n| n as f64 * 1e-12));
            let step = (dt - t).min(DAY - self.phase_us);
            self.phase_us += step;
            t += step;
            if self.phase_us == DAY {
                self.r_nano_um =
                    (self.r_nano_um + self.dr_nano_um).clamp(10_000_000_000, 2_000_000_000_000);
                self.vascular_ppt = (self.vascular_ppt + self.dv_ppt).clamp(0, 1_000_000_000_000);
                reference[0] =
                    (reference[0] + reference[2]).clamp(10_000_000_000, 2_000_000_000_000);
                reference[1] = (reference[1] + reference[3]).clamp(0, 1_000_000_000_000);
                reference[2] = 0;
                reference[3] = 0;
                for j in 0..CLONES {
                    for i in 0..N {
                        self.fitness[j][i] += self.fitness_step[j][i];
                    }
                }
                self.fitness_step = [[0; N]; CLONES];
                self.contrast = [0; CLONES];
                self.phase_us = 0;
                self.dr_nano_um = 0;
                self.dv_ppt = 0;
            }
        }
        if dt > 0 {
            self.drug_age_us = h.matched.age(dt, self.drug_age_us);
            self.pd_age_us = h.pd1.age(dt, self.pd_age_us);
        }
        self.reference = Some(reference);
        Ok(deltas)
    }
}

pub struct Prepared {
    pub deltas: Vec<Rates>,
    memory: Memory,
    host: Host,
    plasma: f64,
    anti: f64,
}

// Only a new spatial day reads the host. A resumed fractional day already
// owns its front velocity. Use the same microsecond clock as Memory::advance.
pub(super) fn growth_times(req: &super::LivingBodyRequest, start: u64, dt: u64) -> Vec<u64> {
    let phase = req.checkpoint.as_ref().and_then(|cp| cp.tumour_domain)
        .map_or(0, |memory| memory.phase_us);
    let first = if phase == 0 { 0 } else { DAY - phase };
    std::iter::successors(Some(first), |t| t.checked_add(DAY))
        .take_while(|&t| t < dt).map(|t| start + t).collect()
}

pub fn prepare(
    req: &super::LivingBodyRequest,
    course: crate::functional_regulation::Course,
    h: Host,
    growth_host: impl FnMut(u64, Host) -> Result<Host, String>,
) -> Result<Prepared, String> {
    let p = req.tumour_spatial.unwrap_or_default();
    let mut memory = req
        .checkpoint
        .as_ref()
        .and_then(|cp| cp.tumour_domain)
        .unwrap_or_else(|| Memory::initial(course.state(0.).assay.marker, p));
    if !h.po2.is_finite() || h.po2 <= 0. || !h.glucose.is_finite() || h.glucose <= 0. {
        return Err("invalid perfused tumour substrate boundary".into());
    }
    let dt = (req.horizon_days * DAY as f64).round() as u64;
    let plasma = h.matched.at(dt, memory.drug_age_us, 4.) * p.exposure_scale;
    let anti = h.pd1.at(dt, memory.pd_age_us, 7.);
    let deltas = memory.advance(dt, p, &h, course, growth_host)?;
    // The exact final edge has no host PK row. Persist age zero, not the
    // unstarted day-zero comparator, for an ensuing maintenance request.
    let end = req.observation_day();
    for d in req.drugs.iter().filter(|d| d.dose_scale > 0. && d.start_day > 0. && d.start_day == end) {
        if d.id == course.drug() {
            memory.drug_age_us = Some(0);
        } else if d.id == "pembrolizumab" {
            memory.pd_age_us = Some(0);
        }
    }
    Ok(Prepared {
        deltas,
        memory,
        host: h,
        plasma,
        anti,
    })
}

pub fn evaluate(
    req: &super::LivingBodyRequest,
    course: crate::functional_regulation::Course,
    mix: Mixture,
    prepared: Prepared,
    cancer: &Value,
) -> Result<(Value, Memory), String> {
    let Prepared {
        deltas,
        memory,
        host: h,
        plasma,
        anti,
    } = prepared;
    let p = req.tumour_spatial.unwrap_or_default();
    let counts: Option<Vec<u64>> = if cancer["active"] == true {
        let n = cancer["total_cells"]
            .as_u64()
            .ok_or("missing primary population")?;
        let c = cancer["clones"]
            .as_array()
            .ok_or("missing clone ledger")?
            .iter()
            .map(|x| x["cells"].as_u64().ok_or("missing clone count"))
            .collect::<Result<Vec<_>, _>>()?;
        if c.iter().sum::<u64>() != n {
            return Err("inconsistent primary counts".into());
        }
        if n == 0 {
            return Ok((
                json!({"status":"primary_extinct","viable_cells":0,"shells":[],"radius_um":0.}),
                memory,
            ));
        }
        Some(c)
    } else {
        None
    };
    let (r, v) = memory.state();
    let grid = Grid::new(r);
    let intrinsic = mix.intrinsic_response();
    let m = solve(r, v, p, &h, plasma, anti, intrinsic);
    let living = gradient(|i| grid.volume[i] * (1. - m.dead[i]));
    let profile = clone_rates(&m, r, intrinsic);
    let phase = memory.phase_us as f64 / DAY as f64;
    let fitness: Profiles = std::array::from_fn(|j| {
        gradient(|i| {
            (memory.fitness[j][i] as f64 + phase * memory.fitness_step[j][i] as f64) * 1e-12
        })
    });
    let distribution = counts.as_ref().map(|c| {
        c.iter()
            .enumerate()
            .map(|(j, &n)| {
                // Normalize each lineage separately, so shell assignment
                // cannot create a second death or mutate a clone identity.
                allocate(n, gradient(|i| living[i] * fitness[j][i].exp()))
            })
            .collect::<Vec<_>>()
    });
    let states = distribution
        .as_ref()
        .map(|bins| {
            locate_states(
                &bins[0],
                &cancer["regulatory_selection"]["wild_type_cells_by_state"],
            )
        })
        .transpose()?;
    let entry = plasma * h.matched.kp;
    let tolerant = mix.persister_fraction();
    let shells: Vec<_> = (0..N).map(|i| {
        let by_clone = distribution.as_ref().map(|d|d.iter().map(|row|row[i]).collect::<Vec<_>>());
        let cells = by_clone.as_ref().map(|c|c.iter().sum::<u64>());
        let kill = m.occ[i] * intrinsic * (1. - m.slow[i]);
        let immune = m.immune[i];
        json!({
            "r_um":r*(i as f64+0.5)/N as f64,"volume_fraction":grid.volume[i],
            "po2_mmhg":m.o.x[i],"glucose_mmol_l":m.g.x[i],"drug_free_um":m.drug.flux.x[i],
            "ifp_mmhg":m.drug.pressure[i],"outward_velocity_um_s":m.drug.outward[i],
            "uptake_um_s":m.drug.uptake[i],"uptake_vmax_um_s":m.drug.vmax[i],
            "lactate_excess_mmol_l":m.lac.x[i],"hif_response":m.hif[i],"necrotic_fraction":m.dead[i],
            "hypoxic_slow_fraction_of_viable":m.slow[i],
            "slow_or_tolerant_fraction_wt":tolerant+(1.-tolerant)*m.slow[i],
            "cd8_relative_density":m.cd8.x[i],"immune_pressure":immune,
            "drug_occupancy":m.occ[i],"drug_pressure_wt":kill,
            "combined_pressure_wt":kill+(1.-kill)*immune,
            "viable_cells":cells,"viable_cells_by_clone":by_clone,
            "growth_per_day_by_clone":profile.map(|rates|rates[i]),
            "selection_weight_by_clone":fitness.map(|rates|rates[i].exp()),
            "wild_type_cells_by_state":states.as_ref().map(|a|a[i])
        })
    }).collect();
    let ledgers = json!({"oxygen_mmhg_s":m.o.ledger(),"glucose_mmol_l_s":m.g.ledger(),
    "drug_um_s":m.drug.flux.ledger(),"lactate_mmol_l_s":m.lac.ledger(),"cd8_relative_s":m.cd8.ledger()});
    let rim_occ = ratio(entry, h.matched.ic50);
    let mean_occ = grid.mean(&m.occ);
    let drug_effect = grid.mean(&gradient(|i| m.occ[i] * intrinsic * (1. - m.slow[i])));
    // At a fractional observation the active front speed is the one
    // held from the last integration boundary, not a fresh Euler step.
    let applied_rate = if memory.phase_us == 0 {
        m.dr
    } else {
        memory.dr_nano_um as f64 * 1e-9
    };
    let applied_rate = if (r <= 10. && applied_rate < 0.) || (r >= 2000. && applied_rate > 0.) {
        0.
    } else {
        applied_rate
    };
    let mut summary = json!({
      "status":"representative_microdomain","evidence_status":"illustrative",
      "scope":"Matched radial growth contrast feeds primary birth/death hazards. Conditional surviving shell distributions.",
      "spatial_growth_delta_day":deltas.last().map(|x|x[0]),
      "spatial_growth_delta_day_by_clone":deltas.last(),
      "capillary_po2_mmhg":0.40*h.po2,
      "order":"centre_to_rim","signature":mix.assay.marker.cancer(),"radius_um":r,
      "vascular_access":v,"angiogenic_drive":m.sprout,"radius_rate_um_day":applied_rate,
      "necrotic_volume_fraction":grid.mean(&m.dead),
      "viable_hypoxic_volume_fraction":grid.mean(&gradient(|i|m.hif[i]*(1.-m.dead[i]))),
      "arterial_po2_mmhg":h.po2,"blood_glucose_mmol_l":h.glucose,"host_cd8_supply":h.cd8,
      "host_cd8_efficacy":h.efficacy,"pd1_blockade":ratio(anti,h.pd1.ic50),
      "wt_scope":"Pressure uses the selected primary WT mixture; local counts are nested allocations in regulatory_selection.order.",
      "matched_drug":course.drug(),"drug_plasma_free_um":plasma,"drug_inlet_um":entry,"exposure_scale":p.exposure_scale,"systemic_unbound_auc_fold":h.matched.auc_fold,
      "uptake_km_um":m.drug.km,"ifp_scale":p.ifp_scale,
      "viable_cells":counts.as_ref().map(|c|c.iter().sum::<u64>()),"clone_order":cancer["clones"].as_array().map(|c|c.iter().map(|x|&x["id"]).collect::<Vec<_>>()),
      "regulatory_persister_fraction_wt":tolerant,
      "response_budget_wt":{"boundary_occupancy":rim_occ,"penetration_loss":rim_occ-mean_occ,
        "intrinsic_loss":mean_occ*(1.-intrinsic),"slow_cycling_loss":mean_occ*intrinsic-drug_effect,
        "remaining_drug_pressure":drug_effect},

      "oxygen_diffusivity_um2_s":1800.0,"o2_vmax_mmhg_s":VMAX*p.oxygen_extraction_rel,"o2_km_mmhg":KM,
      "hif_half_response_mmhg":10.0,"necrosis_half_response_mmhg":2.0,
      "evidence_pmids":["2646512","2369726","1735668","24430128","4044662","16862189","17255361","25428505","28114271"]
    });
    summary["balance"] = ledgers;
    summary["shells"] = Value::Array(shells);
    Ok((summary, memory))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn nonlinear_transport_closes_each_face_and_preserves_the_passive_limit() {
        for r in [80., 380., 760.] {
            let p = Input::default();
            let grid = Grid::new(r);
            let avascular = delivery(&grid, r, p, 1., ZERO, ZERO, 0.45);
            let mut sink = 0.;
            for i in 0..N {
                sink += grid.volume[i] * avascular.uptake[i];
                let y = avascular.flux.x[i];
                let next = if i + 1 < N {
                    avascular.flux.x[i + 1]
                } else {
                    1.
                };
                let area = 3. * ((i + 1) as f64 / N as f64).powi(2) / r;
                let net = p.drug_diffusivity_um2_s * grid.face[i] * (next - y)
                    - area * avascular.outward[i] * y;
                assert!((net - sink).abs() < 1e-12);
            }
            let drained = delivery(&grid, r, Input { ifp_scale: 0., ..p }, 1., ZERO, ZERO, 0.45);
            assert!(drained.flux.x[0] > avascular.flux.x[0]);
            assert!(drained.pressure.iter().all(|v| *v == 0.));
        }
    }
    #[test]
    fn sphere_matches_analytic_reaction_diffusion_limit() {
        for r in [40., 100., 180., 230., 380.] {
            let grid = Grid::new(r);
            let o = grid.solve(1800., 1., [0.55; N], ZERO, ZERO);
            let x = r * (0.55_f64 / 1800.).sqrt();
            assert!((o.x[0] - x / x.sinh()).abs() < 0.003);
            assert!((o.surface - o.sink).abs() < 1e-10);
            let flat = grid.solve(65., 3., ZERO, ZERO, ZERO);
            assert!(flat.x.iter().all(|v| (v - 3.).abs() < 1e-11));
        }
    }
    #[test]
    fn exact_nested_cell_marginals_even_when_rare() {
        for bins in [
            [0, 0, 0, 1, 0, 0, 0, 0],
            [0; 8],
            [1, 2, 2, 7, 1, 8, 1, 3],
            [77, 123, 5224, 0, 599, 0, 330, 1],
        ] {
            let wt = allocate(bins.iter().sum(), Grid::new(300.).volume);
            let cells = locate_states(&wt, &json!(bins)).unwrap();
            for i in 0..N {
                assert_eq!(cells[i].iter().sum::<u64>(), wt[i]);
            }
            for j in 0..8 {
                assert_eq!(cells.iter().map(|r| r[j]).sum::<u64>(), bins[j]);
            }
        }
    }
}
