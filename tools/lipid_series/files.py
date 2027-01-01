"""Small readers and writers that close their files."""
import csv
import json


def read_json(path):
    with open(path, encoding="utf-8") as h:
        return json.load(h)


def write_json(data, path, **k):
    with open(path, "w", encoding="utf-8", newline="\n") as h:
        json.dump(data, h, **k)


def read_tsv(path):
    """Rows as dictionaries; lines that start with # are remarks."""
    with open(path, encoding="utf-8", newline="") as h:
        return list(csv.DictReader((x for x in h if not x.startswith("#")), delimiter="\t"))


def read_text(path):
    with open(path, encoding="utf-8", newline="") as h:
        return h.read()
