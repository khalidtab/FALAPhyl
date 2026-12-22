# ANCOM-BC2 module (Task 12): the taxonomy of each feature of a biom file, from its observation metadata "taxonomy".
# Usage: python ancombc2_taxonomy.py <table.biom> <taxonomy.tsv>
# Writes "#OTU ID<TAB>taxonomy" and one line per feature. A taxonomy given as a list (["k__Bacteria", "p__Firmicutes",
# ...]) is joined with "; " over its non-empty parts; one given as text is kept as it is; a feature without one (or a
# biom file without observation metadata) gets an empty field. Read by abc2m_read_taxonomy() in ancombc2_utils.R.
# (biom convert --header-key taxonomy joins a text's characters one by one, and stops on an HDF5 file in which some
# features have no taxonomy.)
import math
import sys

from biom import load_table


def text(value):
    if value is None:
        return ""
    if isinstance(value, bytes):
        value = value.decode("utf-8", "replace")
    if isinstance(value, str):
        out = value.strip()
    elif isinstance(value, float):
        out = "" if math.isnan(value) else str(value)
    else:
        try:
            parts = list(value)
        except TypeError:
            parts = [value]
        out = "; ".join(p for p in (text(x) for x in parts) if p)
    return " ".join(out.split())        # no tab or line break inside a field


def main(src, dst):
    table = load_table(src)
    ids = table.ids(axis="observation")
    md = table.metadata(axis="observation")
    with open(dst, "w", encoding="utf-8") as out:
        out.write("#OTU ID\ttaxonomy\n")
        for i, fid in enumerate(ids):
            m = md[i] if md is not None else None
            out.write("%s\t%s\n" % (fid, text(m.get("taxonomy") if m else None)))
    print("%d features, %d with a taxonomy" % (len(ids), sum(1 for i in range(len(ids)) if md is not None and md[i] and text(md[i].get("taxonomy")))))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
