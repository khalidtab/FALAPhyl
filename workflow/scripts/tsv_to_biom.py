# A feature table made from the counts of a biom file (decontam, batch correction), as a biom file of its own that keeps
# the taxonomy and the other metadata of the features. The text file with the counts has no place for them.
# Usage: python tsv_to_biom.py <counts.tsv> <source.biom> <out.biom>
# Without metadata in the source, the output is what biom convert --to-json --table-type="OTU table" writes.
import sys

from biom import load_table
from biom.parse import generatedby


def plain(value):
    """A value of an HDF5 biom file as a JSON biom file can hold it: numbers as Python's own, not numpy's, and text as text.
    biom-format 2.1.8 reads the text of most columns (not the taxonomy) as bytes, and newer versions the lists of text."""
    value = value.tolist() if hasattr(value, "tolist") else value
    if isinstance(value, bytes):
        return value.decode("utf-8", "replace")
    return [plain(v) for v in value] if isinstance(value, (list, tuple)) else value


def main(counts, source_file, out):
    table, source = load_table(counts), load_table(source_file)
    ids, metadata = table.ids(axis="observation"), source.metadata(axis="observation")
    kept = {}
    if metadata is not None:
        known = dict(zip(source.ids(axis="observation"), metadata))
        kept = {i: {key: plain(value) for key, value in known[i].items()} for i in ids if known.get(i)}
        table.add_metadata(kept, axis="observation")
    table.type = "OTU table"
    with open(out, "w") as file:
        file.write(table.to_json(generatedby()))
    print("%d of %d features have the metadata of %s" % (len(kept), len(ids), source_file))


if __name__ == "__main__":
    main(*sys.argv[1:])
