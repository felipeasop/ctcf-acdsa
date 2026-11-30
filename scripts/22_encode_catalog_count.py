#!/usr/bin/env python3
"""Count released human TF ChIP-seq experiments on GRCh38 in the ENCODE portal.

The portal changes over time, so the query URL, UTC timestamp and counts are
saved in results/revision_encode_catalog.json; a new run reflects the current portal.
"""
import argparse
import datetime
import json
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
URL = ("https://www.encodeproject.org/search/?type=Experiment&assay_title=TF+ChIP-seq&status=released"
       "&replicates.library.biosample.donor.organism.scientific_name=Homo+sapiens&assembly=GRCh38"
       "&limit=0&format=json")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=ROOT / "results/revision_encode_catalog.json")
    args = p.parse_args()
    request = urllib.request.Request(URL, headers={"Accept": "application/json", "User-Agent": "ctcf-acdsa"})
    with urllib.request.urlopen(request, timeout=60) as response:
        data = json.load(response)
    targets = next(f for f in data["facets"] if f["field"] == "target.label")
    payload = {"schema_version": 1, "status": "bookkeeping (portal state at query time)", "query_url": URL,
               "queried_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
               "experiments": data["total"], "distinct_targets": len(targets["terms"])}
    args.output.write_text(json.dumps(payload, indent=2) + "\n")
    print(json.dumps(payload))


if __name__ == "__main__":
    main()
