//! Reciprocal albumin trafficking between plasma and non-pulmonary tissue.
//! The two-bed resting convention implies ~5%/h plasma escape (PMID 739785).
//! Away from rest, reduced throughput is an engineering hypothesis. This is
//! neither a new permeability model nor an additional water or renal flux.
use super::{Compartment, CompartmentState, CompartmentTransfer, Species, Transfers};
use crate::lymphatics::{ISF_PLASMA_PROTEIN_RATIO, REST_LYMPH_ML_DAY};

pub(crate) fn resting_tissue(r: &CompartmentState) -> f64 {
    let plasma_g_l = r.albumin_plasma_g / r.plasma_volume_l;
    ISF_PLASMA_PROTEIN_RATIO * plasma_g_l * r.interstitial_volume_l
}

pub(super) fn inventory(r: &CompartmentState, x: &CompartmentState) -> Result<f64, String> {
    let mass = resting_tissue(r) + x.albumin_isf_delta_g;
    if !mass.is_finite() || mass < 0. {
        return Err("invalid interstitial albumin inventory".into());
    }
    Ok(mass)
}

/// Shared trafficking conductance limited by both donor ceilings, L/h.
/// At equivalent resting flow F, the gross rates are F * ratio * P/Vp0
/// and F * I/Vi0 (g/h). Limit the former by the available exchange surface
/// and plasma donor concentration, the latter by live lymph flow * I/Vi.
/// Keep the same partition on both legs: water alone cannot move the
/// equilibrium protein masses. The surface and flow constraints overlap,
/// so only the tighter constraint applies.
fn throughput(r: &CompartmentState, x: &CompartmentState, perfused: f64) -> f64 {
    let rest = REST_LYMPH_ML_DAY / 24_000.;
    let lymph = rest + crate::bus_cardiorenal_pk::lymph_delta_l_h(x, r);
    let escape = rest * perfused * (r.plasma_volume_l / x.plasma_volume_l).min(1.);
    let returning = lymph * (r.interstitial_volume_l / x.interstitial_volume_l);
    escape.min(returning)
}

/// Freeze the flow limits at the accepted left edge, then integrate the
/// linear two-pool equation exactly. Rates apply to masses, so a common dilution or
/// a water-only volume transfer cannot manufacture a protein source.
/// The existing water equation owns all net filtration and lymph water.
pub(super) fn exchange(
    r: &CompartmentState,
    x: &CompartmentState,
    hours: f64,
    perfused: f64,
    net: &mut Transfers,
) -> Result<(), String> {
    let ext = net.d_albumin_g;
    if hours == 0. || (x.albumin_plasma_g == r.albumin_plasma_g
        && x.albumin_isf_delta_g == 0. && ext == 0.) {
        return Ok(());
    }
    let tissue = inventory(r, x)?;
    let reference_tissue = resting_tissue(r);
    let total = r.albumin_plasma_g + reference_tissue;
    let out_share = reference_tissue / total;
    let flow_l_h = throughput(r, x, perfused);
    let z = hours * flow_l_h * (ISF_PLASMA_PROTEIN_RATIO / r.plasma_volume_l
        + 1. / r.interstitial_volume_l);
    let relax = -(-z).exp_m1();
    // Exact solution with a uniform net plasma source over this cell.
    // This integrates only the redistribution of that source. Do not
    // add a second hepatic credit or subtract shed protein again.
    let source_weight = if z < 1e-5 {
        z * (0.5 - z / 6.)
    } else {
        1. - relax / z
    };
    let excess = (x.albumin_plasma_g * reference_tissue - tissue * r.albumin_plasma_g) / total;
    let to_isf = excess * relax + ext * out_share * source_weight;
    if to_isf > x.albumin_plasma_g + ext || -to_isf > tissue {
        return Err("insufficient albumin for plasma exchange".into());
    }
    CompartmentTransfer::exchange(
        net, Compartment::Plasma, Compartment::Interstitial, Species::AlbuminG, to_isf,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::conservation_bus::{Boundary, ConservationBusState, Subject};
    use serde_json::Value;

    #[test]
    fn equilibrium_donor_limits_and_source_composition() {
        for subject in [Subject::MaleRef, Subject::FemaleRef] {
            let r = CompartmentState::reference(subject);
            let mut x = r;
            x.plasma_volume_l *= 0.8;
            let mut net = Transfers::default();
            exchange(&r, &x, 24., 1., &mut net).unwrap();
            assert_eq!(net.d_albumin_g, 0.);
            assert_eq!(net.d_albumin_isf_g, 0.);
            let mut empty = r;
            empty.albumin_isf_delta_g = -resting_tissue(&r);
            empty.albumin_plasma_g = 0.;
            exchange(&r, &empty, 48., 1., &mut net).unwrap();
            assert!(net.d_albumin_g.abs() < 1e-12);
            empty.albumin_isf_delta_g -= 1.;
            assert!(exchange(&r, &empty, 1., 1., &mut net).is_err());
            for input in [-18., 0., 8.] {
                let run = |n: usize| {
                    let mut s = r;
                    s.albumin_plasma_g -= 10.;
                    let mut carry = CompartmentState::zeros();
                    for _ in 0..n {
                        let ext = input / n as f64;
                        let mut d = Transfers { d_albumin_g: ext, ..Default::default() };
                        exchange(&r, &s, 24. / n as f64, 1., &mut d).unwrap();
                        assert!((Boundary::measured(&d).albumin_g - ext).abs() < 1e-13);
                        (s, carry) = s.apply(&d, carry);
                        assert!(s.albumin_plasma_g >= 0. && inventory(&r, &s).unwrap() >= 0.);
                    }
                    assert!((s.albumin_plasma_g - r.albumin_plasma_g + s.albumin_isf_delta_g
                        + 10. - input).abs() < 1e-12);
                    s
                };
                let a = run(1);
                let b = run(288);
                let c = run(1440);
                for end in [b, c] {
                    assert!((a.albumin_plasma_g - end.albumin_plasma_g).abs() < 1e-12);
                }
            }
        }
    }

    #[test]
    fn recruitment_and_lymph_limit_exchange_without_a_new_water_source() {
        for subject in [Subject::FemaleRef, Subject::MaleRef] {
            let r = CompartmentState::reference(subject);
            let mut x = r;
            x.albumin_plasma_g *= 0.5;
            let transfer = |x: &CompartmentState, perfused| {
                let mut d = Transfers::default();
                exchange(&r, x, 1., perfused, &mut d).unwrap();
                assert_eq!(d.d_albumin_g, -d.d_albumin_isf_g);
                assert_eq!(Boundary::measured(&d).water_l, 0.);
                d.d_albumin_g
            };
            let full = transfer(&x, 1.);
            let low = transfer(&x, 0.5);
            assert!(full > low && low > 0.);
            assert_eq!(transfer(&x, 0.), 0.);
            let mut empty = x;
            empty.albumin_isf_delta_g = -resting_tissue(&r);
            assert!(transfer(&empty, 1.) < 0.);
            let mut donor = x;
            donor.albumin_plasma_g = 0.;
            donor.interstitial_volume_l *= 2.;
            let lymph = REST_LYMPH_ML_DAY / 24_000.
                + crate::bus_cardiorenal_pk::lymph_delta_l_h(&donor, &r);
            assert_eq!(throughput(&r, &donor, 1.), lymph / 2.);
            let available = lymph * inventory(&r, &donor).unwrap() / donor.interstitial_volume_l;
            assert!(transfer(&donor, 1.) > 0. && transfer(&donor, 1.) <= available);
            println!("LIMIT {subject:?} full={full} half={low} return_ceiling={available}");
        }
    }

    #[test]
    fn exact_interstitial_mass_and_carry_are_required_together() {
        for subject in [Subject::MaleRef, Subject::FemaleRef] {
            let mut state = ConservationBusState::reference(subject);
            state.stocks.albumin_isf_delta_g = -1.125;
            state.carry.albumin_isf_delta_g = 1e-17;
            for fed in [false,true] {
                if fed {
                    state.fed = Some(crate::bus_metabolism_acidbase::fed::Signals::start(&state.snapshot(0).unwrap()));
                }
                let wire = serde_json::to_value(state).unwrap();
                assert_eq!(wire["version"], if fed { 4 } else { 3 });
                let restore = |v: Value| serde_json::from_value::<ConservationBusState>(v);
                assert_eq!(restore(wire.clone()).unwrap(), state);
                for key in ["stocks", "carry"] {
                    let mut broken = wire.clone();
                    broken[key].as_object_mut().unwrap().remove("albumin_isf_delta_g");
                    assert!(restore(broken).is_err());
                }
                let mut depleted = wire;
                depleted["stocks"]["albumin_isf_delta_g"] = Value::from("-300");
                assert!(restore(depleted).is_err());
            }
        }
    }
}

#[cfg(test)]
#[path = "bus_albumin_panel.rs"]
mod panel;
