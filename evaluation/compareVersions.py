"""Compare two evaluation runs (e.g. v1 baseline vs v2) and attribute classification changes.

Reads ``oncogenicityPredictions-vs-<label>.csv`` from a baseline and a candidate
output folder and writes a markdown report (docs/v2-design.md section 8):

- category agreement per reference set, on all rows and on rows evaluable in both runs
- rescues (oncogenic reference: undercalled before, oncogenic now), new undercalls,
  new overcalls, and moves within the oncogenic family
- every variant whose classification or availability changed, with the evidence
  lanes whose effective score changed and the v2 change each is attributed to,
  read from evidence codes and ``matchedData``
- agreement with and without variants that a CIViC assertion established (circularity check)

Usage:

    python evaluation/compareVersions.py --baseline-dir evaluation/output \\
        --candidate-dir evaluation/output/v2 --out evaluation/output/v2/comparison-v1-v2.md
"""

from __future__ import annotations

import argparse
import csv
import json
from collections import Counter
from pathlib import Path

LABELS = ("Horak", "OncoV1Manual", "ClinVar")
LANES = ("population", "computational", "hotspots", "predictive", "om1", "op2", "functional")
CATEGORY = {
    "Benign": "B",
    "Likely Benign": "B",
    "VUS": "V",
    "Likely Oncogenic": "O",
    "Oncogenic": "O",
}
RANK = {"B": 0, "V": 1, "O": 2}


def load_predictions(path: Path) -> dict[str, dict]:
    rows: dict[str, dict] = {}
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            row["unavailable"] = json.loads(row["predictionUnavailable"] or "false")
            row["summary"] = json.loads(row["evidenceSummary"] or "{}")
            rows.setdefault(row["variant"], row)
    return rows


def category(classification: str | None) -> str | None:
    return CATEGORY.get((classification or "").strip())


def effective_score(lane: dict | None) -> int:
    if not lane or lane.get("status") != "applied":
        return 0
    return int(lane.get("score") or 0)


def lane_label(lane: dict | None) -> str:
    if not lane:
        return "-"
    code = lane.get("evidenceCode") or ("0" if lane.get("status") == "applied" else lane.get("status"))
    if lane.get("status") == "suppressed":
        code = f"{lane.get('evidenceCode')} (suppressed)"
    return str(code)


def attribute_lane(name: str, old: dict | None, new: dict | None) -> str:
    md_new = (new or {}).get("matchedData") or {}
    md_old = (old or {}).get("matchedData") or {}
    if name == "predictive":
        if "CIViC" in (md_new.get("establishedBy") or []):
            return "CIViC assertion (5.8)"
        if md_new.get("ovs1RoleBasis") == "dual_role_policy":
            return "dual-role OVS1 policy (5.1)"
        if md_new.get("sbp2SplicingCheck") in {"predicted_impact", "no_predicted_impact"}:
            return "SpliceAI SBP2 check (2)"
        if md_old.get("geneRole") != md_new.get("geneRole"):
            return f"OncoKB gene roles (5.1): {md_old.get('geneRole')} -> {md_new.get('geneRole')}"
        if md_new.get("establishedBy") == ["ClinVar"] or md_old.get("matchedVariationId"):
            return "ClinVar match (classification changes since baseline, or title-based matching fix)"
    if name == "computational":
        lines = md_new.get("op1Lines") or []
        if "SpliceAI" in lines and "CADD" not in lines:
            return "SpliceAI OP1 line (2)"
        old_cadd, new_cadd = md_old.get("caddPhred"), md_new.get("caddPhred")
        if old_cadd is not None and new_cadd is not None and abs(old_cadd - new_cadd) > 0.5:
            return f"CADD correction (plugin instead of dbNSFP): {old_cadd:.1f} -> {new_cadd:.1f}"
    if name == "hotspots":
        if md_new.get("sheet") == "noncoding_hotspots":
            return "TERT non-coding table (5.4)"
        if "cBioPortal supplement" in (md_new.get("countSources") or {}).values():
            return "hotspot supplement (5.7)"
    if name == "functional":
        if md_new.get("matchType") == "protein":
            return "ClinMAVE protein-level match (5.2)"
        if md_old.get("resolvedGeneRole") != md_new.get("resolvedGeneRole") and md_new.get("resolvedGeneRole"):
            return f"OncoKB gene roles (5.1): {md_old.get('resolvedGeneRole')} -> {md_new.get('resolvedGeneRole')}"
        if "not included in the retained ClinMAVE dataset" in ((old or {}).get("evidenceStatement") or ""):
            return "ClinMAVE panel expansion (5.2)"
    if name == "om1" and "ai_assisted_verified" in str(md_new.get("matchedDomains") or md_new):
        return "OM1 extracted ranges (5.3)"
    if (old or {}).get("status") == "suppressed" or (new or {}).get("status") == "suppressed":
        return "interaction rule (suppression changed)"
    return "unattributed - investigate"


def compare(label: str, baseline: dict[str, dict], candidate: dict[str, dict]) -> dict:
    stats = Counter()
    changed = []
    civic_variants = set()
    both_rows = []
    for variant, new in candidate.items():
        old = baseline.get(variant)
        if old is None:
            stats["onlyInCandidate"] += 1
            continue
        ref = category(new["referenceClassification"])
        old_cat = None if old["unavailable"] else category(old["predictedClassification"])
        new_cat = None if new["unavailable"] else category(new["predictedClassification"])
        predictive_md = ((new["summary"].get("oncogenicityEvidence") or {}).get("predictive") or {}).get(
            "matchedData"
        ) or {}
        if "CIViC" in (predictive_md.get("establishedBy") or []):
            civic_variants.add(variant)
        if old_cat is not None and new_cat is not None:
            both_rows.append((variant, ref, old_cat, new_cat))
        if ref == "O" and old_cat in {"V", "B"} and new_cat == "O":
            stats["rescues"] += 1
        if ref == "O" and old_cat == "O" and new_cat in {"V", "B"}:
            stats["newUndercalls"] += 1
        if ref in {"B", "V"} and old_cat is not None and new_cat is not None and RANK[new_cat] > RANK[ref] >= RANK[old_cat]:
            stats["newOvercalls"] += 1
        if old_cat == "O" and new_cat == "O" and old["predictedClassification"] != new["predictedClassification"]:
            stats["oncogenicFamilyMoves"] += 1
        if old["predictedClassification"] != new["predictedClassification"] or old["unavailable"] != new["unavailable"]:
            lanes = []
            for lane in LANES:
                old_lane = (old["summary"].get("oncogenicityEvidence") or {}).get(lane)
                new_lane = (new["summary"].get("oncogenicityEvidence") or {}).get(lane)
                if effective_score(old_lane) != effective_score(new_lane) or lane_label(old_lane) != lane_label(new_lane):
                    lanes.append(
                        {
                            "lane": lane,
                            "old": lane_label(old_lane),
                            "new": lane_label(new_lane),
                            "delta": effective_score(new_lane) - effective_score(old_lane),
                            "cause": attribute_lane(lane, old_lane, new_lane)
                            if effective_score(old_lane) != effective_score(new_lane)
                            else "no score change",
                        }
                    )
            causes = sorted({item["cause"] for item in lanes if item["delta"] != 0})
            if old["unavailable"] and not new["unavailable"]:
                causes = ["annotation recovered (VEP retry, 5.5)"]
            elif new["unavailable"] and not old["unavailable"]:
                causes = ["prediction unavailable in candidate - investigate"]
            changed.append(
                {
                    "variant": variant,
                    "gene": new["gene"],
                    "reference": new["referenceClassification"],
                    "old": "unavailable" if old["unavailable"] else f"{old['predictedClassification']} ({old['predictedScore']})",
                    "new": "unavailable" if new["unavailable"] else f"{new['predictedClassification']} ({new['predictedScore']})",
                    "lanes": lanes,
                    "causes": causes,
                }
            )
    return {"stats": stats, "changed": changed, "civic": civic_variants, "both": both_rows}


def agreement(rows: list[tuple], which: int) -> tuple[int, int]:
    usable = [row for row in rows if row[1] is not None]
    return sum(1 for row in usable if row[which] == row[1]), len(usable)


def run_summary(rows: dict[str, dict]) -> tuple[int, int, int, int]:
    total = len(rows)
    unavailable = sum(1 for row in rows.values() if row["unavailable"])
    agree = sum(
        1
        for row in rows.values()
        if not row["unavailable"] and category(row["predictedClassification"]) == category(row["referenceClassification"])
    )
    undercalls = sum(
        1
        for row in rows.values()
        if not row["unavailable"]
        and category(row["referenceClassification"]) == "O"
        and category(row["predictedClassification"]) in {"V", "B"}
    )
    return total, unavailable, agree, undercalls


def pct(numerator: int, denominator: int) -> str:
    return f"{numerator}/{denominator} ({numerator / denominator:.1%})" if denominator else "n/a"


def render(results: dict[str, dict], runs: dict[str, tuple]) -> str:
    lines = ["# Evaluation comparison: baseline vs candidate", ""]
    lines += [
        "| Reference set | Rows | Unavailable (base → cand) | Category agreement, all rows (base → cand) | "
        "Like-for-like agreement (base → cand) | Oncogenic undercalls (base → cand) |",
        "| --- | ---: | --- | --- | --- | --- |",
    ]
    for label, result in results.items():
        base, cand = runs[label]
        both = result["both"]
        lines.append(
            f"| {label} | {cand[0]} | {base[1]} → {cand[1]} | {pct(base[2], base[0] - base[1])} → "
            f"{pct(cand[2], cand[0] - cand[1])} | {pct(*agreement(both, 2))} → {pct(*agreement(both, 3))} | "
            f"{base[3]} → {cand[3]} |"
        )
    lines += ["", "## Change counts", "", "| Reference set | Rescues | New undercalls | New overcalls | Moves within oncogenic family | Changed rows |", "| --- | ---: | ---: | ---: | ---: | ---: |"]
    for label, result in results.items():
        stats = result["stats"]
        lines.append(
            f"| {label} | {stats['rescues']} | {stats['newUndercalls']} | {stats['newOvercalls']} | "
            f"{stats['oncogenicFamilyMoves']} | {len(result['changed'])} |"
        )
    cause_counts = Counter(
        cause.split(":")[0] for result in results.values() for item in result["changed"] for cause in item["causes"]
    )
    lines += ["", "## Changes by attributed cause (all sets)", ""]
    lines += [f"- {cause}: {count}" for cause, count in cause_counts.most_common()]
    lines += ["", "## CIViC circularity check", ""]
    for label, result in results.items():
        both = result["both"]
        without = [row for row in both if row[0] not in result["civic"]]
        lines.append(
            f"- {label}: {len(result['civic'])} variants established by CIViC; like-for-like candidate agreement "
            f"{pct(*agreement(both, 3))} with them, {pct(*agreement(without, 3))} without"
        )
    for label, result in results.items():
        lines += ["", f"## Changed classifications: {label}", ""]
        if not result["changed"]:
            lines.append("None.")
            continue
        lines += ["| Variant | Gene | Reference | Baseline | Candidate | Lanes (base → cand, Δ) | Attributed to |", "| --- | --- | --- | --- | --- | --- | --- |"]
        for item in sorted(result["changed"], key=lambda entry: (entry["gene"], entry["variant"])):
            lanes = "; ".join(
                f"{lane['lane']}: {lane['old']} → {lane['new']} ({lane['delta']:+d})" for lane in item["lanes"] if lane["delta"]
            )
            lines.append(
                f"| `{item['variant']}` | {item['gene']} | {item['reference']} | {item['old']} | {item['new']} | "
                f"{lanes or '-'} | {'; '.join(item['causes']) or '-'} |"
            )
    lines.append("")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description="Compare two evaluation runs.")
    parser.add_argument("--baseline-dir", type=Path, default=Path("evaluation/output"))
    parser.add_argument("--candidate-dir", type=Path, default=Path("evaluation/output/v2"))
    parser.add_argument("--labels", nargs="+", default=list(LABELS))
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)

    results, runs = {}, {}
    for label in args.labels:
        name = f"oncogenicityPredictions-vs-{label}.csv"
        baseline = load_predictions(args.baseline_dir / name)
        candidate = load_predictions(args.candidate_dir / name)
        results[label] = compare(label, baseline, candidate)
        runs[label] = (run_summary(baseline), run_summary(candidate))
    args.out.write_text(render(results, runs), encoding="utf-8")
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
