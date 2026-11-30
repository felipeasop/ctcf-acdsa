"""Read executed cohorts and TOMTOM records into common records."""
import csv
import json
import math
from pathlib import Path


def cohort_settings(design, cohort):
    """Discovery and reference settings of the cohort's factor."""
    factor = design["cohort_factors"][cohort]
    target = design["factors"][factor]
    discovery = dict(design["discovery"], width=target["width"])
    reliability = dict(design["reliability"])
    reliability.update(target)
    reliability["factor"] = factor
    return discovery, reliability


def reference_catalog(design):
    """Load the reference motifs."""
    root = Path(__file__).resolve().parents[2] / "references"
    return {factor: (root / settings["reference_file"]).read_text()
            for factor, settings in design["factors"].items()}


def evaluation_protocol(inputs, order, pseudocount, minimum_overlap=None):
    """Scoring settings and input paths."""
    protocol = {"inputs": inputs, "order": order, "pseudocount": float(pseudocount),
        "score": "maximum_both_strands_log_odds_v1", "metrics": "AP_grouped_ties_AUROC_half_ties_v1"}
    if minimum_overlap is not None:
        protocol["tomtom_minimum_overlap"] = int(minimum_overlap)
    return json.dumps(protocol, sort_keys=True)


def tomtom_rows(path):
    # The header tells an empty result from a broken file; values stay strings.
    with path.open() as f:
        reader = csv.DictReader((line for line in f if line.strip() and not line.startswith("#")), delimiter="\t")
        required = {"Query_ID", "Target_ID", "p-value", "E-value", "q-value", "Overlap", "Optimal_offset", "Orientation"}
        if not required <= set(reader.fieldnames or []):
            raise ValueError(f"missing TOMTOM columns: {path}")
        rows = list(reader)
    for row in rows:
        for key in ("p-value", "E-value", "q-value"):
            value = float(row[key])
            if not math.isfinite(value) or value < 0 or (key != "E-value" and value > 1):
                raise ValueError(f"invalid TOMTOM {key}: {path}")
    return rows


def recovers_reference(matches, minimum_overlap, p_threshold=0.05):
    """TOMTOM match to the reference: p <= threshold over at least `minimum_overlap` columns."""
    return any(float(m["p-value"]) <= p_threshold and int(m["Overlap"]) >= minimum_overlap for m in matches)


def discovery_runs(source):
    # Every planned task must be complete.
    source = Path(source)
    configs = sorted(source.glob("*/config.json"))
    plan = source / "plan.json"
    expected = json.loads(plan.read_text())["tasks"] if plan.exists() else None
    if expected is not None and len(configs) != len(expected):
        raise ValueError("discovery plan is incomplete; inspect failures before evaluation")
    completed = []
    for config in configs:
        path = config.parent / "result.json"
        if not path.exists():
            raise ValueError(f"discovery has no completed result: {config.parent}")
        result = json.loads(path.read_text())
        if result["status"] != "complete" or result["task"] != json.loads(config.read_text())["task"]:
            raise ValueError(f"inconsistent discovery result: {path}")
        completed.append(result)
    if expected is not None:
        serialize = lambda task: json.dumps(task, sort_keys=True)
        if sorted(map(serialize, expected)) != sorted(serialize(r["task"]) for r in completed):
            raise ValueError("completed discoveries differ from the saved execution plan")
    for result, config in zip(completed, configs):
        yield dict(result["task"], run_id=result["run_id"], directory=config.parent,
                   discovery_background=result["discovery_background"],
                   background=result["task"].get("background", f"markov{result['task']['markov_order']}"))
