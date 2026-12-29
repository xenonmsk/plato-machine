#!/usr/bin/env python3
"""Validate a public research snapshot offline. Usage: python3 -IB validate_public.py public.json"""
from datetime import date, datetime
from pathlib import Path
import argparse
import json
import re
import unicodedata
from urllib.parse import urlsplit

COUNTS = {"attempts", "lemmas", "reviews", "accepted"}
STATUS = {"active", "on_hold", "archived", "closed_external", "closed_internal", "pilot", "audit"}
LABELS = {"short", "title", "field", "summary", "history", "result"}
LINKS = {"source", "card"}
HOSTS = {"oeis.org", "www.erdosproblems.com", "people.maths.ox.ac.uk", "arxiv.org",
         "lefttosolve.com", "math.stackexchange.com", "mathoverflow.net"}

def check(value, detail):
    if not value:
        raise ValueError(detail)

def unique(pairs):
    obj = dict(pairs)
    check(len(obj) == len(pairs), "Duplicate field")
    return obj

def keys(obj, expected):
    check(type(obj) is dict and set(obj) == expected, "Unexpected or missing fields")

def text(value):
    check(type(value) is str and 1 <= len(value.strip()) <= 500, "Invalid editorial text")
    check(not any(unicodedata.category(c).startswith("C") for c in value), "Control character")
    check(not re.search(r"(?i)[<>@]|://|\b[a-f0-9]{32,}\b|(?:^|\s)[~/]", value), "Unexpected text content")

def counts(row):
    for k in COUNTS:
        check(type(row[k]) is int and row[k] >= 0, "Invalid count")
    check(row["attempts"] >= row["lemmas"] >= row["accepted"], "Counts outside subset")

def reconcile(row, children):
    for k in COUNTS:
        check(row[k] == sum(child[k] for child in children), "Totals disagree")

def audit(raw):
    data = json.loads(raw.decode("utf-8"), object_pairs_hook=unique)
    keys(data, {"schema", "asOf", "problems", "totals", "definitions"})
    check(type(data["schema"]) is int and data["schema"] == 1, "Unknown schema")
    stamp = data["asOf"]
    check(type(stamp) is str and re.fullmatch(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}Z", stamp),
          "Invalid snapshot format")
    last = datetime.strptime(stamp, "%Y-%m-%dT%H:%M:%SZ").date()
    keys(data["definitions"], COUNTS | {"daily", "status"})
    for note in data["definitions"].values():
        text(note)
    keys(data["totals"], COUNTS | {"problems"})
    counts(data["totals"])
    items = data["problems"]
    check(type(items) is list and items and type(data["totals"]["problems"]) is int
          and len(items) == data["totals"]["problems"], "Problem count disagrees")
    ids = set()
    for p in items:
        keys(p, COUNTS | LABELS | LINKS | {"id", "status", "daily", "first", "last"})
        text(p["id"])
        check(re.fullmatch(r"[a-z0-9]+(?:-[a-z0-9]+)*", p["id"]) and p["id"] not in ids,
              "Invalid or repeated problem id")
        ids.add(p["id"])
        check(type(p["status"]) is str and p["status"] in STATUS, "Unknown status")
        for k in LABELS:
            text(p[k])
        for k in LINKS:
            link = p[k]
            check(type(link) is str and len(link) <= 500 and re.fullmatch(r"https://[A-Za-z0-9._~/?=&#-]+",link),
                  "Invalid source link")
            url = urlsplit(link)
            check(url.netloc in HOSTS and url.path.startswith("/"), "Unknown source")
        counts(p)
        days = p["daily"]
        check(type(days) is list, "Invalid activity data")
        dates = []
        for row in days:
            keys(row, COUNTS | {"date"})
            counts(row)
            d = row["date"]
            check(type(d) is str and re.fullmatch(r"\d{4}-\d{2}-\d{2}",d)
                  and date.fromisoformat(d) <= last and (not dates or d > dates[-1]), "Invalid day")
            check(row["attempts"] + row["reviews"] > 0, "Unexpected empty day")
            dates.append(d)
        check(p["first"] == (dates[0] if dates else None)
              and p["last"] == (dates[-1] if dates else None), "Date bounds disagree")
        reconcile(p, days)
    reconcile(data["totals"],items)
    return data["totals"]

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path, nargs="?", default=Path("public.json"))
    path = parser.parse_args().file
    try:
        result = audit(path.read_bytes())
    except (OSError, ValueError, TypeError, RecursionError):
        raise SystemExit("Snapshot invalid. Check encoding, schema, links, counters and dates.")
    print("Valid snapshot", json.dumps(result, sort_keys=True))

if __name__ == "__main__":
    main()
