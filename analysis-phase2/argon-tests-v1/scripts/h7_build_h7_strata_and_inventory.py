#!/usr/bin/env python3
"""Build frozen stratum table and culture inventory for H7 testing."""

import os
import csv
import json
from collections import defaultdict, Counter
from pathlib import Path

ROOT = Path(os.environ.get("EQ_WORKBENCH_ROOT", str(Path(__file__).resolve().parents[3])))
H7_DIR = ROOT / "enrichment-paper/argon-tests-20261014/H7"
P1 = ROOT / "enrichment-paper/review-loop-20261013/analysis"

DISCORDANT_CULTURES = {
    "60-CO-Gs": {"CO-5": True, "D23": False, "substrate": ["crude oil"]},
    "60-NaB-A": {"NaB-1": True, "D30": False, "substrate": ["benzoate"]},
    "60-MO-A":  {"MO-1": True, "D8": False, "substrate": ["mineral oil"]},
    "60-MO-M":  {"MO-2": True, "D9": False, "substrate": ["mineral oil"]}
}

def load_tsv(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def get_substrate_class(substrates):
    if not substrates:
        return "Basal"
    if any(s in ["benzoate", "phenol"] for s in substrates):
        return "Aromatic"
    if any(s in ["crude oil", "mineral oil"] for s in substrates):
        return "Hydrocarbon"
    if any(s in ["acetate", "pyruvate"] for s in substrates):
        return "Organic_Acid"
    if any(s in ["glucose", "sucrose", "starch"] for s in substrates):
        return "Saccharide"
    return "Other"

def main():
    print("Loading raw cohort tables...")
    overlay = load_tsv(P1 / "author-culture-overlay.tsv")
    recipes = {r["sample"]: r for r in load_tsv(P1 / "media-recipes-corrected.tsv")}
    genomes = load_tsv(P1 / "bakta-cohort-v1/genome-inventory.tsv")
    lineages = load_tsv(P1 / "bakta-lineage-units.tsv")

    inv_by_id = {r["mag_id"]: r for r in genomes}
    strict_mags = {r["mag_id"] for r in genomes if float(r["completeness"]) > 90 and float(r["contamination"]) < 5}
    strict_ani95 = {r["genome"]: r["representative"] for r in lineages if r["cohort"] == "primary" and r["ani_threshold"] == "95"}
    strict_ani999 = {r["genome"]: r["representative"] for r in lineages if r["cohort"] == "primary" and r["ani_threshold"] == "99.9"}

    # Group samples by culture
    cult2samples = defaultdict(list)
    for r in overlay:
        cult2samples[r["culture_id"]].append(r["sample"])

    # 1. Build Discordance Audit Table
    disc_rows = []
    for cid, info in sorted(DISCORDANT_CULTURES.items()):
        sids = cult2samples[cid]
        for sid in sids:
            rec = recipes.get(sid, {})
            disc_rows.append({
                "culture_id": cid,
                "folder": sid,
                "lb_mentioned_flag": rec.get("lb_mentioned", "Unknown"),
                "recorded_substrates": rec.get("recorded_substrates", "[]"),
                "raw_medium_recipe": rec.get("raw_medium", ""),
                "expected_by_older_folder": str(info.get(sid, "N/A")),
                "ambiguity_status": "Discordant LB Recipe Flag"
            })

    disc_path = H7_DIR / "h7_discordance_audit.tsv"
    with open(disc_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(disc_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(disc_rows)
    print(f"Wrote discordance audit to {disc_path}")

    # 2. Build Culture Inventory Table
    cult_rows = []
    for cid, sids in sorted(cult2samples.items()):
        pfx = cid.split("-")[0]
        m_recs = [recipes.get(s, {}) for s in sids]
        subs = sorted(list({s for rec in m_recs for s in json.loads(rec.get("recorded_substrates", "[]"))}))
        s_class = get_substrate_class(subs)
        
        lb_flags = sorted(list({rec.get("lb_mentioned") for rec in m_recs}))
        is_ambig = cid in DISCORDANT_CULTURES
        
        # LB coding schemes
        if is_ambig:
            lb_primary = "AMBIGUOUS_EXCLUDED"
            lb_sens_true = "True"
            lb_sens_false = "False"
        else:
            lb_val = any(rec.get("lb_mentioned") == "True" for rec in m_recs)
            lb_primary = str(lb_val)
            lb_sens_true = str(lb_val)
            lb_sens_false = str(lb_val)

        # Genomes in culture
        c_all_mags = [m for m, rec in inv_by_id.items() if rec["sample_id"] in sids]
        c_strict_mags = [m for m in c_all_mags if m in strict_mags]
        c_ani95 = sorted(list({strict_ani95[m] for m in c_strict_mags}))
        c_ani999 = sorted(list({strict_ani999[m] for m in c_strict_mags}))
        
        families = Counter(inv_by_id[m]["classification"].split(";")[4].replace("f__", "") for m in c_strict_mags if len(inv_by_id[m]["classification"].split(";")) > 4)
        dom_fam = families.most_common(1)[0][0] if families else "None"

        cult_rows.append({
            "culture_id": cid,
            "folders": ";".join(sorted(sids)),
            "recorded_prefix": pfx,
            "substrates": json.dumps(subs),
            "substrate_class": s_class,
            "lb_flags_observed": ";".join(lb_flags),
            "is_lb_ambiguous": str(is_ambig),
            "lb_primary": lb_primary,
            "lb_sensitivity_older_true": lb_sens_true,
            "lb_sensitivity_reseq_false": lb_sens_false,
            "total_genomes": len(c_all_mags),
            "strict_genomes": len(c_strict_mags),
            "ani95_species_count": len(c_ani95),
            "ani95_species_list": ";".join(c_ani95),
            "ani999_strain_count": len(c_ani999),
            "ani999_strain_list": ";".join(c_ani999),
            "dominant_family": dom_fam
        })

    cult_path = H7_DIR / "h7_culture_inventory.tsv"
    with open(cult_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(cult_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(cult_rows)
    print(f"Wrote culture inventory ({len(cult_rows)} cultures) to {cult_path}")

    # 3. Build Stratum Summary Table across Codings
    stratum_rows = []
    schemes = [
        ("PRIMARY_EXCLUSION", "lb_primary"),
        ("SENSITIVITY_OLDER_LB_TRUE", "lb_sensitivity_older_true"),
        ("SENSITIVITY_RESEQ_LB_FALSE", "lb_sensitivity_reseq_false")
    ]

    for scheme_name, lb_col in schemes:
        group_cults = defaultdict(list)
        for r in cult_rows:
            lb_val = r[lb_col]
            if lb_val == "AMBIGUOUS_EXCLUDED":
                continue
            group_cults[(r["recorded_prefix"], r["substrate_class"], r["substrates"], lb_val)].append(r)

        for (pfx, s_class, subs, lb_val), c_list in sorted(group_cults.items()):
            all_strict = []
            all_ani95 = set()
            all_ani999 = set()
            for cr in c_list:
                mags = [m for m in cr["ani999_strain_list"].split(";") if m]
                all_ani999.update(mags)
                spps = [s for s in cr["ani95_species_list"].split(";") if s]
                all_ani95.update(spps)
                all_strict.append(cr["strict_genomes"])

            stratum_rows.append({
                "coding_scheme": scheme_name,
                "prefix": pfx,
                "substrate_class": s_class,
                "specific_substrates": subs,
                "lb_condition": lb_val,
                "named_cultures": len(c_list),
                "strict_mag_sum": sum(all_strict),
                "deduplicated_ani999_strains": len(all_ani999),
                "deduplicated_ani95_species": len(all_ani95),
                "culture_ids": ";".join(sorted(cr["culture_id"] for cr in c_list))
            })

    strat_path = H7_DIR / "h7_stratum_table.tsv"
    with open(strat_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(stratum_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(stratum_rows)
    print(f"Wrote stratum table ({len(stratum_rows)} strata) to {strat_path}")

if __name__ == "__main__":
    main()
