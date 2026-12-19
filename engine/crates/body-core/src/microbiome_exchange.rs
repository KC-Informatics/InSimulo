//! Guild-level flux accounting, not a donor genome or a genome-scale
//! optimisation. Rates below are in mmol of substrate equivalents per day.
//! The meal fibre-equivalent ledger and the enterohepatic steroid ledger
//! remain the sole owners of their stocks.
use super::{liver_lobule::Supply, GutLiverAxisOutput};
use crate::microbiome::MicrobiomeState;
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Input {
    pub carnitine_mmol_day: f64,
    pub oct2_activity: f64,
    pub mate1_activity: f64,
    pub butyrate_activity: f64,
    pub choline_mmol_day: f64,
    pub tryptophan_mmol_day: f64,
    pub tyrosine_mmol_day: f64,
    pub oat1_activity: f64,
    pub oat3_activity: f64,
    pub sulfation_activity: f64,
    pub antibiotic_load: f64,
    /// Hours from the start of the local antibiotic challenge. Omit for
    /// steady exposure. This interface does not receive the host clock.
    pub elapsed_hours: Option<f64>,
    pub fmo3_activity: f64,
    pub bsh_activity: f64,
    pub bai_activity: f64,
}
impl Default for Input {
    fn default() -> Self {
        Self {
            carnitine_mmol_day: 0.,
            oct2_activity: 1.,
            mate1_activity: 1.,
            butyrate_activity: 1.,
            choline_mmol_day: 4.,
            tryptophan_mmol_day: 5.,
            tyrosine_mmol_day: 6.,
            oat1_activity: 1.,
            oat3_activity: 1.,
            sulfation_activity: 1.,
            antibiotic_load: 0.,
            elapsed_hours: None,
            fmo3_activity: 1.,
            bsh_activity: 1.,
            bai_activity: 1.,
        }
    }
}
impl Input {
    pub fn check(self) -> Result<(), String> {
        for (k, v, hi) in [
            ("carnitine_mmol_day", self.carnitine_mmol_day, 20.),
            ("oct2_activity", self.oct2_activity, 2.),
            ("mate1_activity", self.mate1_activity, 2.),
            ("butyrate_activity", self.butyrate_activity, 2.),
            ("choline_mmol_day", self.choline_mmol_day, 20.),
            ("tryptophan_mmol_day", self.tryptophan_mmol_day, 25.),
            ("tyrosine_mmol_day", self.tyrosine_mmol_day, 25.),
            ("oat1_activity", self.oat1_activity, 2.),
            ("oat3_activity", self.oat3_activity, 2.),
            ("sulfation_activity", self.sulfation_activity, 2.),
            ("antibiotic_load", self.antibiotic_load, 1.),
            ("elapsed_hours", self.elapsed_hours.unwrap_or(0.), 87600.),
            ("fmo3_activity", self.fmo3_activity, 2.),
            ("bsh_activity", self.bsh_activity, 2.),
            ("bai_activity", self.bai_activity, 2.),
        ] {
            if !(0.0..=hi).contains(&v) {
                return Err(format!("microbiome_exchange.{k} must lie in 0..={hi}"));
            }
        }
        Ok(())
    }
}

#[derive(Clone, Copy)]
pub(super) struct Community {
    bac: f64,
    bif: f64,
    mucin: f64,
    biomass: f64,
    bile: f64,
    but: f64,
    enteric: f64,
    cytokines: f64,
    secondary: f64,
}
impl Community {
    pub fn from(x: &MicrobiomeState) -> Self {
        let c = &x.host.colonocyte_and_barrier;
        let h = &x.host.metabolic_and_hepatic;
        let guild = |id: &str| x.guilds[id].relative_abundance;
        Self {
            bac: guild("bacteroides"),
            bif: guild("bifidobacterium"),
            mucin: guild("akkermansia"),
            biomass: x.totals.colon_biomass_ratio,
            bile: guild("bile_clostridia"),
            but: guild("butyrate_producers"),
            enteric: guild("enterobacteriaceae"),
            cytokines: c.mucosal_il6_tnf_fold,
            secondary: h.secondary_bile_acid_fraction,
        }
    }
}

// A maintained broad-spectrum exposure competes with biomass renewal:
// dB/dt = renewal*(1-B) - suppression*B. Time is hours since onset.
// The host's antibiotic_day4 preset is already perturbed. It does not
// itself apply another kill term. This field is an additional challenge.
#[derive(Clone, Copy)]
struct Exposure {
    equilibrium: f64,
    rate: f64,
    activity: f64,
}
impl Input {
    fn exposure(self) -> Exposure {
        let renewal = std::f64::consts::LN_2 / 48.;
        let rate = renewal + 0.065 * self.antibiotic_load;
        let equilibrium = renewal / rate;
        let activity = self.elapsed_hours.map_or(equilibrium, |h| {
            equilibrium + (1. - equilibrium) * (-rate * h).exp()
        });
        Exposure {
            equilibrium,
            rate,
            activity,
        }
    }
}

impl Community {
    fn exposed(mut self, e: Exposure) -> Self {
        // Modulate total load and functional conversion capacity, without
        // inventing a new set of unnormalised taxon abundances.
        self.biomass *= e.activity;
        self.secondary *= e.activity;
        self
    }
}

struct Toxin {
    total_umol_l: f64,
    secretion_ml_min: f64,
    clearance_l_day: f64,
    free_fraction: f64,
}
impl Toxin {
    // Local constant-flow solution. Renal filtration and OAT1/3 secretion
    // act on the free pool, while measured total concentration includes
    // the protein-bound pool. Assumed free fractions and intrinsic rates
    // distinguish the two solutes (relative clearance, PMID 23813557).
    fn solve(
        p: Input,
        e: Exposure,
        gfr: f64,
        volume_l: f64,
        production: f64,
        fu: f64,
        transport: [f64; 2],
    ) -> Self {
        let intrinsic = p.oat1_activity * transport[0] + p.oat3_activity * transport[1];
        let secretion = fu * intrinsic * (gfr / 105.);
        let clearance = 1.44 * (fu * gfr + secretion);
        let initial = 1000. * production / clearance;
        // The initial steady state uses this subject's renal function.
        // Convolve the exponentially declining source with renal removal.
        let total_umol_l = match p.elapsed_hours {
            None => initial * e.equilibrium,
            Some(h) if e.equilibrium == 1. || h == 0. => initial,
            Some(h) => {
                let k = clearance / (24. * volume_l);
                let gap = (k - e.rate).abs();
                let overlap = if gap == 0. {
                    h
                } else {
                    -(-gap * h).exp_m1() / gap
                };
                let transient = (-k * h).exp() + k * (-k.min(e.rate) * h).exp() * overlap;
                initial * (e.equilibrium + (1. - e.equilibrium) * transient)
            }
        };
        Self {
            total_umol_l,
            secretion_ml_min: secretion,
            clearance_l_day: clearance,
            free_fraction: fu,
        }
    }
    fn report(&self, formation: f64) -> serde_json::Value {
        serde_json::json!({"sulfated_mmol_day":formation,"free_fraction":self.free_fraction,
            "free_umol_l":self.total_umol_l*self.free_fraction,
            "oat_secretion_ml_min":self.secretion_ml_min,"clearance_l_day":self.clearance_l_day,
            "renal_excretion_mmol_day":self.clearance_l_day*self.total_umol_l/1000.})
    }
}

fn sat(x: f64) -> f64 {
    x / (1. + x)
}
#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn renal_binding_and_antibiotic_clearance() {
        let p = Input {
            antibiotic_load: 0.85,
            ..Default::default()
        };
        let solve =
            |p: Input, gfr| Toxin::solve(p, p.exposure(), gfr, 14., 0.2, 0.075, [240., 90.]);
        let start = Input {
            elapsed_hours: Some(0.),
            ..p
        };
        let end = Input {
            elapsed_hours: Some(48.),
            ..p
        };
        assert!(solve(start, 105.).total_umol_l > solve(end, 105.).total_umol_l);
        assert!(solve(end, 105.).total_umol_l > solve(p, 105.).total_umol_l);
        assert!(solve(end, 30.).total_umol_l > solve(end, 105.).total_umol_l);
        let blocked = Input {
            oat1_activity: 0.,
            oat3_activity: 0.,
            ..p
        };
        assert_eq!(solve(blocked, 105.).secretion_ml_min, 0.);
        assert!(solve(blocked, 105.).total_umol_l > solve(p, 105.).total_umol_l);
        assert!(Input {
            antibiotic_load: f64::NAN,
            ..p
        }
        .check()
        .is_err());
    }
}

// Joint report for the native JSON host and the streaming section writer.
// Keep the core guild projection separate from the aromatic subledger.
pub(super) type Report = serde_json::Value;

pub(super) fn evaluate(
    g: &GutLiverAxisOutput,
    p: Input,
    meal_scale: f64,
    colon: Option<[f64; 5]>,
    male: bool,
    s: &Supply,
    gfr: f64,
) -> Report {
    let mut out = serde_json::to_value(guild::evaluate(g, p, meal_scale, colon, male, s, gfr))
        .expect("microbial flux ledger");
    let exposure = p.exposure();
    let fiber = sat(g.diet_fiber_g_day / 20.);
    let escape = sat((1. + fiber) / 14.);
    let original = g.community;
    let distal = p.tryptophan_mmol_day * escape;
    let ipa_base = distal * sat(original.bile * original.biomass * fiber);
    let ipa = ipa_base * exposure.activity;
    let indole_base = (distal - ipa_base) * sat(original.biomass * (0.55 + original.enteric));
    let indole = indole_base * exposure.activity;
    let substrate = p.tryptophan_mmol_day - distal;
    let kyn = out["tryptophan"]["kynurenine"].as_f64().expect("finite kynurenine");
    let extract = |normal: f64| {
        if s.portal <= 0. || s.delivered <= 0. {
            return 0.;
        }
        s.delivered / s.portal * (-((1. - normal).ln() * 1050. * s.functional / s.delivered).exp_m1())
    };
    // Tyrosine (C9N) -> hydroxyphenylacetate -> p-cresol (C7),
    // two CO2 equivalents and one N equivalent transferred to other pools.
    // Sulfation adds no C or N. Include both sulfate and precursor in
    // the ledger, and do not count the same aromatic ring twice.
    let tyr_distal = p.tyrosine_mmol_day * escape;
    let cresol_base = tyr_distal * sat(original.biomass * (0.6 + original.bile));
    let cresol = cresol_base * exposure.activity;
    let sulfation = extract(1. - 0.12_f64.powf(p.sulfation_activity));
    let is_flux = indole * sulfation;
    let pcs_flux = cresol * sulfation;
    let volume = if male { 14. } else { 11.2 };
    let is = Toxin::solve(
        p,
        exposure,
        gfr,
        volume,
        indole_base * sulfation,
        0.075,
        [240., 90.],
    );
    let pcs = Toxin::solve(
        p,
        exposure,
        gfr,
        volume,
        cresol_base * sulfation,
        0.04,
        [65., 115.],
    );
    let trp_other = distal - ipa - indole + substrate - kyn;
    let tyr_other = p.tyrosine_mmol_day - cresol;
    let unconverted_indole = indole - is_flux;
    let unconverted_cresol = cresol - pcs_flux;
    let c_in = 11. * p.tryptophan_mmol_day + 9. * p.tyrosine_mmol_day;
    let n_in = 2. * p.tryptophan_mmol_day + p.tyrosine_mmol_day;
    let c_out = 11. * (trp_other + ipa)
        + 10. * kyn
        + kyn
        + 8. * (is_flux + unconverted_indole)
        + 3. * indole
        + 9. * tyr_other
        + 7. * (pcs_flux + unconverted_cresol)
        + 2. * cresol;
    let n_out = 2. * (trp_other + kyn)
        + ipa
        + is_flux
        + unconverted_indole
        + tyr_other
        + (ipa + indole + cresol);
    let mut aromatic = serde_json::json!({
        "gfr_ml_min":gfr,"tyrosine_input":p.tyrosine_mmol_day,"tyrosine_distal":tyr_distal,
        "indole":indole,"p_cresol":cresol,"pyruvate":indole,"co2":2.*cresol,
        "formate":kyn,"nitrogen_to_other_pools":ipa+indole+cresol,
        "unsulfated_indole":unconverted_indole,"unsulfated_p_cresol":unconverted_cresol,

        "carbon_residual_mmol_day":c_in-c_out,"nitrogen_residual_mmol_day":n_in-n_out,
    });
    aromatic["indoxyl_sulfate"] = is.report(is_flux);
    aromatic["p_cresyl_sulfate"] = pcs.report(pcs_flux);
    out["aromatic_fermentation"] = aromatic;
    out["antibiotic_activity_fraction"] = exposure.activity.into();
    out["indoxyl_sulfate_umol_l"] = is.total_umol_l.into();
    out["p_cresyl_sulfate_umol_l"] = pcs.total_umol_l.into();
    if let Some(ids) = out["pmids"].as_array_mut() {
        ids.insert(0, "23813557".into());
    }
    out
}

mod guild {
use super::*;

// Reaction extents in mmol/day. H2O and oxido-reduction equivalents are
// explicit. The hydrogen sink is a methane potential, not a measured guild.
struct Fermentation {
    products: [f64; 3],
    hexose: f64,
    lactate: f64,
    acetate_used: f64,
    lactate_used: f64,
    co2: f64,
    h2: f64,
    water: f64,
}
impl Fermentation {
    fn ledger(&self) -> Ledger {
        let [a, p, b] = self.products;
        let l = self.lactate;
        let carbon = 6. * self.hexose - (2. * a + 3. * p + 4. * b + 3. * l + self.co2);
        let hydrogen = 12. * self.hexose
            - (4. * a + 6. * p + 8. * b + 6. * l + 2. * self.h2 + 2. * self.water);
        let oxygen = 6. * self.hexose - (2. * (a + p + b + self.co2) + 3. * l + self.water);
        Ledger {
            acetate_to_butyrate: self.acetate_used,
            atom_residual_mmol: [carbon, hydrogen, oxygen],
            co2: self.co2,
            fermented_hexose: self.hexose,
            h2: self.h2,
            lactate_residual: l,
            lactate_to_butyrate: self.lactate_used,
            net_water: self.water,
        }
    }
}
impl Community {
    fn ferment(self, fiber: f64, scale: f64, p: Input) -> Fermentation {
        // One anhydrohexose unit per 162.14 mg available polysaccharide.
        // Quasi-steady fluxes. The relative community controls hydrolysis
        // and competition between lactate sinks. See PMID 15960680.
        let degraders = (self.bac + self.bif + self.mucin) * self.biomass;
        let hexose = fiber / 0.16214 * sat(6. * degraders) * scale;
        // Bifid shunt: 2 glucose -> 3 acetate + 2 lactate. Allocate
        // hexose among three distinct primary routes before cross-feeding.
        let capacity = (self.bac + self.bif + self.mucin).max(1e-15);
        let bifid = hexose * self.bif / capacity;
        let acid = hexose * self.bac / capacity; // glucose + 2 water -> 2 acetate + 2 CO2 + 4 H2
        let homolactic = (hexose - acid - bifid).max(0.);
        let donor = 2. * homolactic + bifid;
        let acetate = 2. * acid + 1.5 * bifid;
        let sink = self.but * p.butyrate_activity;
        let prop = self.bac + 0.1 * self.mucin;
        let k = sink + prop + 0.06;
        // 4 lactate + 2 acetate -> 3 butyrate + 4 CO2 + 2 H2 + 2 water
        let cross = (donor * sink / k / 4.).min(acetate / 2.);
        // 3 lactate -> 2 propionate + acetate + CO2 + water
        let acrylate = donor * prop / k / 3.;
        Fermentation {
            hexose,
            products: [acetate - 2. * cross + acrylate, 2. * acrylate, 3. * cross],
            lactate: (donor - 4. * cross - 3. * acrylate).max(0.),
            lactate_used: 4. * cross,
            acetate_used: 2. * cross,
            co2: 2. * acid + 4. * cross + acrylate,
            h2: 4. * acid + 2. * cross,
            water: 2. * cross + acrylate - 2. * acid,
        }
    }
    pub(in crate::living_body) fn signals(self, p: Input) -> [f64; 2] {
        // Differential signal relative to the basal 35% secondary share.
        // Relative potencies are illustrative: ligand species are unresolved.
        let active = self.exposed(p.exposure());
        let load = sat(4. * active.biomass * p.bsh_activity)
            * (active.secondary * p.bai_activity).clamp(0., 1.);
        let receptor = load / (load + 0.28);
        let fxr = 1. / (0.75 + 0.5 * receptor);
        let tgr5 = 0.85 + 0.30 * receptor;
        [fxr, tgr5]
    }
    pub(in crate::living_body) fn butyrate(self, fiber: f64, p: Input) -> f64 {
        self.exposed(p.exposure()).ferment(fiber, 1., p).products[2]
    }
}

pub(super) fn evaluate(
    g: &GutLiverAxisOutput,
    p: Input,
    meal_scale: f64,
    colon: Option<[f64; 5]>,
    male: bool,
    s: &Supply,
    gfr: f64,
) -> Report {
    let c = g.community;
    let c = c.exposed(p.exposure());
    let fraction = if s.portal > 0. {
        s.delivered / s.portal
    } else {
        0.
    };
    // Parallel-tube FMO3 extraction of trimethylamine.
    // Healthy systemic fractions are anchors from Boets, PMID 27510655.
    let extract = |normal: f64| {
        if s.delivered <= 0. {
            return 0.;
        }
        fraction * (-((1. - normal).ln() * 1050. * s.functional / s.delivered).exp_m1())
    };
    let mut scfa = std::collections::BTreeMap::new();
    let f = c.ferment(g.diet_fiber_g_day, meal_scale, p);
    let [fxr, tgr5] = g.community.signals(p);
    // Sequential mucosal competition and finite extraction along each
    // sinusoid. Reference systemic availability from PMID 27510655 informs
    // the relative avidities; it is not reapplied to the product fluxes.
    for (i, (name, avidity, clearance, w)) in [
        ("acetate", 0.43, 0.67, [0.8, 1., 1.2]),
        ("propionate", 0.11, 2.30, [1.6, 1., 0.4]),
        ("butyrate", 4., 2.30, [1.4, 1., 0.6]),
    ]
    .into_iter()
    .enumerate()
    {
        let production = f.products[i];
        let portal = production / (1. + avidity * g.barrier_integrity);
        let gut = production - portal;
        let mut stream = portal * fraction;
        let mut zonal = [0.; 3];
        if s.delivered > 0. {
            for j in 0..3 {
                let tau = 350. * clearance * w[j] * s.zone_capacity[j] / s.delivered;
                zonal[j] = stream * (-(-tau).exp_m1());
                stream -= zonal[j];
            }
        }
        let taken = zonal.iter().sum::<f64>();
        let escaped = stream + portal * (1. - fraction);
        scfa.insert(
            name,
            Acid {
                gut_retained_or_metabolised: gut,
                hepatic_uptake: taken,
                portal,
                portal_increment_umol_l: if s.portal > 0. {
                    Some(portal * 1e6 / (1440. * s.portal))
                } else {
                    None
                },
                production,
                residual: production - gut - taken - escaped,
                systemic: escaped,
                zonal_uptake: zonal,
            },
        );
    }
    // The challenge records actual colon inflow and outflow, including
    // pre-existing pool washout if BSEP is blocked. At rest a representative
    // day uses 12% ileal escape and balances the owner's 0.35 µmol/min synthesis.
    let ([initial, inflow, returned, stool, end], window) = match colon {
        Some(m) => (m.map(|v| v / 1000.), "owner_challenge_mmol"),
        None => {
            let input = crate::biliary_and_hepatic_detox::resting_salt(male) * 1.44 * 0.12;
            let loss = (0.35 * 1.44 * fxr).min(input);
            (
                [0., input, input - loss, loss, 0.],
                "steady_turnover_mmol_day",
            )
        }
    };
    // Classify only processed (exiting) steroid cores. The retained pool
    // has unknown composition and never becomes another de novo source.
    let processed = returned + stool;
    let bsh = sat(c.biomass * 4. * p.bsh_activity);
    let converted = (c.secondary * p.bai_activity).clamp(0., 1.);
    let deconj = processed * bsh;
    let secondary = deconj * converted;
    let primary = deconj - secondary;
    let unchanged = processed - deconj;
    let returned_secondary = returned * bsh * converted;
    let bile = Bile {
        basis: window,
        bsh_deconjugated: deconj,
        conjugated_out: unchanged,
        faecal: stool,
        ileocolonic: inflow,
        initial,
        pool_residual: initial + inflow - end - processed,
        portal_return: returned,
        secondary_faecal: secondary - returned_secondary,
        secondary_out: secondary,
        secondary_return: returned_secondary,
        speciation_residual: processed - unchanged - primary - secondary,
        unclassified_end: end,
        unconjugated_primary_out: primary,
    };
    // TMA potential is a community proxy, not a taxon-specific cutC call.
    // Suppression of total fermenting biomass matters during antibiotics.
    let competitors = c.biomass * (0.25 + c.enteric);
    let choline_tma = p.choline_mmol_day * sat(competitors / (3. + p.choline_mmol_day));
    let carnitine_tma = p.carnitine_mmol_day * sat(competitors / (1. + p.carnitine_mmol_day));
    let tma = choline_tma + carnitine_tma;
    let tmao = tma * extract(1. - 0.1_f64.powf(p.fmo3_activity));
    let remaining = tma - tmao;
    let donor = p.choline_mmol_day + p.carnitine_mmol_day;
    let other = donor - tma;
    // OCT2 and MATE1 in series, not additive clearance multipliers.
    // In vitro evidence PMID 29704007; human FE 105 +/-32% (31683880)
    // does not support a dominant net secretion route.
    let serial =
        2. * p.oct2_activity * p.mate1_activity / (p.oct2_activity + p.mate1_activity).max(1e-15);
    let secretion = gfr * 0.05 * serial;
    let clearance = 1.44 * (gfr + secretion);
    let choline = Choline {
        carnitine_input: p.carnitine_mmol_day,
        carnitine_tma,
        choline_input: p.choline_mmol_day,
        choline_tma,
        clearance_proxy_l_day: clearance,
        input: donor,
        non_tma: other,
        residual: donor - other - remaining - tmao,
        secretory_clearance_ml_min: secretion,
        steady_tmao_umol_l: if clearance > 0. {
            Some(1000. * tmao / clearance)
        } else {
            None
        },
        tma_portal: tma,
        tma_unoxidised: remaining,
        tmao,
    };
    // Partition substrate equivalents, not unequal molecular masses. No
    // plasma Kyn/Trp ratio is equated with enzyme activity (PMID 31488951).
    // Resolve a subset of other_distal, which remains the aggregate
    // non-IPA pool on the established tryptophan wire. One indole (C8N)
    // + pyruvate (C3) + ammonia per tryptophan (C11N2). Each IPA retains
    // C11N. Kynurenine retains C10N2 with the last C in formate.
    let fiber = sat(g.diet_fiber_g_day / 20.);
    let escape = sat((1. + fiber) / 14.);
    let distal = p.tryptophan_mmol_day * escape;
    let original = g.community;
    let ipa_base = distal * sat(original.bile * original.biomass * fiber);
    let ipa = ipa_base * p.exposure().activity;
    let substrate = p.tryptophan_mmol_day - distal;
    let kyn = substrate * (0.45 + 0.12 * sat((c.cytokines - 1.).max(0.))) * s.functional * fraction;
    let trp = Tryptophan {
        distal_substrate: distal,
        input: p.tryptophan_mmol_day,
        ipa,
        kynurenine: kyn,
        other_distal: distal - ipa,
        other_host: substrate - kyn,
        residual: p.tryptophan_mmol_day - ipa - (distal - ipa) - kyn - (substrate - kyn),
    };
    Report {
        bile_acids: bile,
        bile_clostridia_rel: c.bile,
        biomass_rel: c.biomass,
        butyrate_producers_rel: c.but,
        choline,
        cross_feeding: f.ledger(),
        fiber_g_day: g.diet_fiber_g_day,
        fxr_cyp7a1_scale: fxr,
        meal_scale,
        pmids: &[
            "15960680", "29704007", "31683880", "37942583", "28478385", "27510655", "24316517",
            "35736002", "23614584", "9776311", "29795366", "31488951", "37126824",
        ],
        profile: g.preset_used.clone(),
        role: "illustrative_adult_guild_fluxes",
        scfa,
        tgr5_incretin_scale: tgr5,
        tryptophan: trp,
        units: "mmol substrate equivalents/day except labelled fields and bile basis",
    }
}

// Only measurement fields belong here. Keep lexical wire order identical to the native map.
#[derive(Serialize)]
struct Ledger {
    acetate_to_butyrate: f64,
    atom_residual_mmol: [f64; 3],
    co2: f64,
    fermented_hexose: f64,
    h2: f64,
    lactate_residual: f64,
    lactate_to_butyrate: f64,
    net_water: f64,
}

#[derive(Serialize)]
struct Acid {
    gut_retained_or_metabolised: f64,
    hepatic_uptake: f64,
    portal: f64,
    portal_increment_umol_l: Option<f64>,
    production: f64,
    residual: f64,
    systemic: f64,
    zonal_uptake: [f64; 3],
}

#[derive(Serialize)]
struct Bile {
    basis: &'static str,
    bsh_deconjugated: f64,
    conjugated_out: f64,
    faecal: f64,
    ileocolonic: f64,
    initial: f64,
    pool_residual: f64,
    portal_return: f64,
    secondary_faecal: f64,
    secondary_out: f64,
    secondary_return: f64,
    speciation_residual: f64,
    unclassified_end: f64,
    unconjugated_primary_out: f64,
}

#[derive(Serialize)]
struct Choline {
    carnitine_input: f64,
    carnitine_tma: f64,
    choline_input: f64,
    choline_tma: f64,
    clearance_proxy_l_day: f64,
    input: f64,
    non_tma: f64,
    residual: f64,
    secretory_clearance_ml_min: f64,
    steady_tmao_umol_l: Option<f64>,
    tma_portal: f64,
    tma_unoxidised: f64,
    tmao: f64,
}

#[derive(Serialize)]
struct Tryptophan {
    distal_substrate: f64,
    input: f64,
    ipa: f64,
    kynurenine: f64,
    other_distal: f64,
    other_host: f64,
    residual: f64,
}

#[derive(Serialize)]
pub(super) struct Report {
    bile_acids: Bile,
    bile_clostridia_rel: f64,
    biomass_rel: f64,
    butyrate_producers_rel: f64,
    choline: Choline,
    cross_feeding: Ledger,
    fiber_g_day: f64,
    fxr_cyp7a1_scale: f64,
    meal_scale: f64,
    pmids: &'static [&'static str],
    profile: String,
    role: &'static str,
    scfa: std::collections::BTreeMap<&'static str, Acid>,
    tgr5_incretin_scale: f64,
    tryptophan: Tryptophan,
    units: &'static str,
}
} // mod guild

// Daily substrate is measured at the ileal boundary. Products retain their
// carbon labels through colonocyte extraction and portal clearance.
pub(crate) const PORTAL_SHARE: f64 = 1. - 0.15 * 0.85;
pub(crate) const PROP_TO_C6: f64 = 0.5 * 0.25 / PORTAL_SHARE;
impl Community {
    pub(crate) fn daily_guild(self, p: Input) -> f64 {
        self.biomass * p.butyrate_activity
    }
}
#[derive(Default, Clone, Copy, serde::Serialize)]
pub(crate) struct DailyColon {
    pub residue_mmol: f64,
    pub fermented_mmol: f64,
    pub fecal_hexose_mmol: f64,
    #[serde(skip)]
    carry: [f64; 3],
    pub scfa_rate_mmol_h: f64,
    pub peak_mmol_h: f64,
    pub peak_min: f64,
    pub pyy_col: f64,
}
pub(crate) fn colonocyte_butyrate_mmol(scfa: f64) -> f64 {
    0.85 * 0.15 * scfa
}

// Steady daily input for the barrier target, independent of observation length.
// Use the same competing exits as the dated ledger, never its terminal output.
pub(crate) fn scheduled_uptake(fibre_g: f64, guild: f64) -> f64 {
    let k = 0.0022 * guild;
    colonocyte_butyrate_mmol(1.8 * fibre_g * crate::gi_transit::nutrients::HEX * k / (k + 1. / 840.))
}
impl DailyColon {
    pub(crate) fn step(&mut self, incoming: f64, guild: f64, dt: f64, time: f64) -> f64 {
        let k = 0.0022 * guild;
        let sum = k + 1. / 840.;
        let leaving = self.residue_mmol * -(-sum * dt).exp_m1();
        let consumed = leaving * k / sum;
        use crate::conservation_bus::credited;
        (self.residue_mmol, self.carry[0]) =
            credited(self.residue_mmol, incoming - leaving, self.carry[0]);
        (self.fermented_mmol, self.carry[1]) =
            credited(self.fermented_mmol, consumed, self.carry[1]);
        (self.fecal_hexose_mmol, self.carry[2]) =
            credited(self.fecal_hexose_mmol, leaving - consumed, self.carry[2]);
        let made = 1.8 * consumed;
        let rate = made * 60. / dt;
        self.scfa_rate_mmol_h = rate;
        self.pyy_col = rate / (rate + 25.);
        if rate > self.peak_mmol_h {
            self.peak_mmol_h = rate;
            self.peak_min = time;
        }
        made * PORTAL_SHARE
    }
}
