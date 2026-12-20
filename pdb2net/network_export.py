"""Network tables and undirected GraphML from the validated CX2 records."""

import csv
from pathlib import Path
import re
from xml.sax.saxutils import escape, quoteattr


def _cell(value):
    # Spreadsheet applications can execute formulas even inside quoted fields.
    if isinstance(value, str) and (value.startswith(("\t", "\r", "\n"))
                                   or value.lstrip().startswith(("=", "+", "-", "@"))):
        return "'" + value
    return value


def write_tables(path: Path, nodes, edges, declarations) -> None:
    for kind, records, fixed in (
        ("nodes", nodes, {"id": "id", "x": "x", "y": "y"}),
        ("edges", edges, {"id": "id", "source": "s", "target": "t"}),
    ):
        fields = declarations[kind]
        with path.with_name(f"{path.stem}_{kind}.csv").open("x", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow([*fixed, *map(_cell, fields)])
            for record in records:
                writer.writerow([
                    *(record[key] for key in fixed.values()),
                    *(_cell(record["v"].get(key, "")) for key in fields),
                ])


_INVALID_XML = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f\ud800-\udfff\ufffe\uffff]")


def _text(value) -> str:
    text = str(value).lower() if isinstance(value, bool) else str(value)
    if _INVALID_XML.search(text):
        raise ValueError("A network attribute contains characters forbidden in GraphML.")
    return text


def write_graphml(path: Path, title, nodes, edges, declarations) -> None:
    """Write one element at a time without building a second graph or XML tree."""
    with path.with_suffix(".graphml").open("x", encoding="utf-8", newline="\n") as stream:
        write = stream.write
        write('<?xml version="1.0" encoding="UTF-8"?>\n')
        write('<graphml xmlns="http://graphml.graphdrawing.org/xmlns">\n')
        keys = {}
        for scope, fields in (
            ("graph", declarations["networkAttributes"]),
            ("node", {"x": {"d": "double"}, "y": {"d": "double"}, **declarations["nodes"]}),
            ("edge", declarations["edges"]),
        ):
            for name, spec in fields.items():
                key = f"d{len(keys)}"
                keys[scope, name] = key
                datatype = "long" if spec["d"] == "integer" else spec["d"]
                write(f'<key id="{key}" for="{scope}" attr.name={quoteattr(_text(name))} attr.type="{datatype}"/>\n')

        def data(scope, values):
            for name, value in values.items():
                text = escape(_text(value)).replace("\r", "&#13;")
                write(f'<data key="{keys[scope, name]}">{text}</data>\n')

        write('<graph id="G" edgedefault="undirected">\n')
        data("graph", {"name": title})
        for node in nodes:
            write(f'<node id="n{node["id"]}">\n')
            data("node", {"x": node["x"], "y": node["y"]})
            data("node", node["v"])
            write("</node>\n")
        for edge in edges:
            write(f'<edge id="e{edge["id"]}" source="n{edge["s"]}" target="n{edge["t"]}">\n')
            data("edge", edge["v"])
            write("</edge>\n")
        write("</graph>\n</graphml>\n")
