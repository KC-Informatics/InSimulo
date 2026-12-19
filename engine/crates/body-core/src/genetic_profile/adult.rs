//! Functional translations only. No sequence interpretation or dose advice.
//! HLA, IFNL3 and CYP4F2 are explicit restricted calls, outside the JAR.
use super::{pharmcat, GeneticCall, PhaseStatus, ResolvedGeneTranslation};
use serde_json::json;

pub const TABLES: &[&str] = &[
    "CYP3A4", "CYP3A5", "UGT1A1", "CYP2B6", "NAT2", "RYR1", "CACNA1S", "G6PD", "MT-RNR1", "CFTR",
];
pub const MARKERS: &[&str] = &["HLA-A", "HLA-B", "CYP4F2", "IFNL3"];

fn marker(gene: &str, a: &str, b: &str) -> Option<String> {
    Some(match gene {
        "CYP4F2" if [a, b].iter().all(|x| matches!(*x, "*1" | "*3")) => format!(
            "{} copies *3",
            usize::from(a == "*3") + usize::from(b == "*3")
        ),
        "IFNL3" if [a, b].iter().all(|x| matches!(*x, "C" | "T")) => {
            format!("rs12979860 {a}{b} (IFNL3/4 locus)")
        }
        "HLA-A" | "HLA-B" => {
            let mut hits = Vec::new();
            for x in [a, b] {
                let x = x.strip_prefix(gene).unwrap_or(x);
                let (left, right) = x.strip_prefix('*')?.split_once(':')?;
                if ![left, right].iter().all(|v| {
                    (2..=3).contains(&v.len())
                        && v.bytes().all(|c| c.is_ascii_digit())
                        && v.parse::<u16>().unwrap_or(0) > 0
                }) {
                    return None;
                }
                let drug = match (gene, x) {
                    ("HLA-A", "*31:01") | ("HLA-B", "*15:02") => "carbamazepine",
                    ("HLA-B", "*57:01") => "abacavir",
                    ("HLA-B", "*58:01") => "allopurinol",
                    _ => continue,
                };
                if !hits.contains(&drug) {
                    hits.push(drug);
                }
            }
            if hits.is_empty() {
                return None;
            }
            format!("positive risk marker: {}", hits.join(", "))
        }
        _ => return None,
    })
}

fn translate(g: &str, a: &str, b: &str) -> Option<String> {
    if MARKERS.contains(&g) {
        return marker(g, a, b);
    }
    let pair = [pharmcat::class(g, a)?, pharmcat::class(g, b)?];
    if g == "MT-RNR1" {
        return (!pair[0].starts_with("Uncertain")).then(|| pair[0].to_ascii_lowercase());
    }
    if matches!(g, "RYR1" | "CACNA1S") {
        return pair
            .contains(&"Malignant Hyperthermia associated")
            .then(|| "Malignant Hyperthermia Susceptibility".into());
    }
    if pair
        .iter()
        .any(|v| matches!(*v, "Uncertain function" | "Unknown function"))
    {
        return None;
    }
    let count = |label| pair.iter().filter(|s| **s == label).count();
    Some(
        match g {
            "G6PD" => match count("IV/Normal") {
                2 => "Normal",
                1 => "Variable",
                _ if count("I/Deficient with CNSHA") == 2 => "Deficient with CNSHA",
                _ => "Deficient",
            },
            "CFTR" if pair.contains(&"ivacaftor responsive") => {
                "ivacaftor responsive in CF patients"
            }
            "CFTR" => "ivacaftor non-responsive in CF patients",
            "NAT2" => ["PM", "IM", "RM"][count("Increased function")],
            _ => match count("No function") + count("Decreased function") {
                2 => "PM",
                1 => "IM",
                _ if g == "CYP2B6" => ["NM", "RM", "UM"][count("Increased function")],
                _ => "NM",
            },
        }
        .into(),
    )
}

pub fn accepts(g: &str, call: &GeneticCall) -> bool {
    (TABLES.contains(&g) || MARKERS.contains(&g))
        && !(g == "G6PD"
            && matches!(
                call.raw_call.as_deref(),
                Some(
                    "hemizygous_deficient" | "homozygous_deficient" | "heterozygous_mosaic" | "ref"
                )
            ))
}

pub fn resolve(
    mut tr: ResolvedGeneTranslation,
    call: &GeneticCall,
    subject: &str,
) -> ResolvedGeneTranslation {
    let gene = &tr.gene;
    let table = TABLES.contains(&gene.as_str());
    tr.mapping_version = if table {
        pharmcat::VERSION
    } else {
        "adult_restricted_marker_v1"
    }
    .into();
    tr.panel = Some("pgx_drug_metabolism".into());
    tr.evidence_tier = Some(
        if table {
            "functional_class"
        } else {
            "restricted_marker"
        }
        .into(),
    );
    let n = if gene == "MT-RNR1" || gene == "G6PD" && subject == "male_ref" {
        1
    } else {
        2
    };
    let raw = call.raw_call.as_deref().unwrap_or("");
    let mut tokens = raw.split('/').map(str::trim).collect::<Vec<_>>();
    if tokens.len() != n
        || call.copy_number.is_some_and(|v| usize::from(v) != n)
        || !matches!(
            call.phase,
            PhaseStatus::Phased | PhaseStatus::ExplicitlyResolvedDiplotype
        )
        || call.supplied_phenotype.is_some()
        || !call.alleles.is_empty()
        || call.strand_confirmed == Some(false)
        || (gene == "IFNL3"
            && (call.locus_id.as_deref() != Some("rs12979860")
                || call.strand_confirmed != Some(true)))
    {
        return tr;
    }
    tokens.sort_unstable();
    if let Some(ph) = translate(gene, tokens[0], tokens[n - 1]) {
        tr.canonical_diplotype = Some(tokens.join("/"));
        tr.response_bucket = Some(ph.clone());
        tr.phenotype = Some(ph);
        tr.clinical_effects = Some(
            json!({"source":tr.mapping_version,"scope":"Adult functional translation only. No prescribing inference."}),
        );
        tr.resolved = true;
        tr.ambiguity_reason = None;
    }
    tr
}
