"""A small checker for the part of JSON Schema that the two schemas of this folder use (no package is needed).

Known words: type, const, enum, pattern, minimum, maximum, minItems, maxItems, uniqueItems, minLength, required, properties, additionalProperties, items, anyOf, $ref to #/$defs.
An unknown word in a schema is an error, so that no rule is ever skipped in silence. Words that start with x- and the notes ($schema, $id, title, description) are left alone."""
from __future__ import annotations

import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
KNOWN = {"type", "const", "enum", "pattern", "minimum", "maximum", "minItems", "maxItems", "uniqueItems", "minLength", "required", "properties", "additionalProperties", "items", "anyOf", "$ref", "$defs"}
NOTES = {"$schema", "$id", "title", "description"}
TYPES = {"object": dict, "array": list, "string": str, "boolean": bool, "null": type(None)}


def load(name):
    with open(os.path.join(HERE, name), encoding="utf-8") as h:
        return json.load(h)


def is_type(v, t):
    if t == "number":
        return isinstance(v, (int, float)) and not isinstance(v, bool) and v == v and abs(v) != float("inf")
    if t == "integer":
        return isinstance(v, int) and not isinstance(v, bool)
    return isinstance(v, TYPES[t])


def resolve(schema, root):
    while "$ref" in schema:
        schema = root["$defs"][schema["$ref"].removeprefix("#/$defs/")]
    return schema


def errors(value, schema, root=None, at="$"):
    """List of 'place: what is wrong'; empty when the value fits."""
    root = root or schema
    schema = resolve(schema, root)
    odd = {k for k in schema if k not in KNOWN | NOTES and not k.startswith("x-")}
    if odd:
        raise ValueError(f"the schema uses words that are not known here: {sorted(odd)}")
    out = []
    if "type" in schema:
        t = schema["type"] if isinstance(schema["type"], list) else [schema["type"]]
        if not any(is_type(value, x) for x in t):
            return [f"{at}: is not {' or '.join(t)}"]
    if "const" in schema and value != schema["const"]:
        out.append(f"{at}: is not {schema['const']!r}")
    if "enum" in schema and value not in schema["enum"]:
        out.append(f"{at}: is none of {schema['enum']}")
    if isinstance(value, str):
        if "pattern" in schema and not re.search(schema["pattern"], value):
            out.append(f"{at}: does not have the form {schema['pattern']}")
        if len(value) < schema.get("minLength", 0):
            out.append(f"{at}: is too short")
    if is_type(value, "number"):
        if value < schema.get("minimum", value) or value > schema.get("maximum", value):
            out.append(f"{at}: is out of range")
    if isinstance(value, list):
        if len(value) < schema.get("minItems", 0) or len(value) > schema.get("maxItems", len(value)):
            out.append(f"{at}: has {len(value)} items")
        if schema.get("uniqueItems") and len({json.dumps(x, sort_keys=True) for x in value}) < len(value):
            out.append(f"{at}: holds an item twice")
        for i, x in enumerate(value if "items" in schema else ()):
            out += errors(x, schema["items"], root, f"{at}[{i}]")
    if isinstance(value, dict):
        known = schema.get("properties", {})
        out += [f"{at}: {k} is missing" for k in schema.get("required", ()) if k not in value]
        for k, x in value.items():
            if k in known:
                out += errors(x, known[k], root, f"{at}.{k}")
            elif schema.get("additionalProperties", True) is False:
                out.append(f"{at}.{k}: is not part of the format")
            elif isinstance(schema.get("additionalProperties"), dict):
                out += errors(x, schema["additionalProperties"], root, f"{at}.{k}")
    if "anyOf" in schema:
        tried = [errors(value, x, root, at) for x in schema["anyOf"]]
        if all(tried):
            out += min(tried, key=len)
    return out
