"""Small readers and writers that close their files."""
import csv
import json
import os


def read_json(path):
    with open(path, encoding="utf-8") as h:
        return json.load(h)


def read_text(path):
    with open(path, encoding="utf-8", newline="") as h:
        return h.read()


def json_text(x):
    """The one way in which packs and proposals are written."""
    return json.dumps(x, ensure_ascii=False, indent=1, sort_keys=False) + "\n"


def write_text(text, path):
    """Writes beside the target first, so that a stopped program leaves no half file."""
    with open(path + ".part", "w", encoding="utf-8", newline="\n") as h:
        h.write(text)
    os.replace(path + ".part", path)


def read_tsv(path):
    """Rows as dictionaries; lines that start with # are remarks."""
    with open(path, encoding="utf-8", newline="") as h:
        return list(csv.DictReader((x for x in h if not x.startswith("#")), delimiter="\t"))


def write_tsv(rows, columns, path):
    write_text("".join("\t".join(str(r.get(c, "")) for c in columns) + "\n" for r in [dict(zip(columns, columns)), *rows]), path)
