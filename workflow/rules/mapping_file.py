# The mapping files data/{sample}.txt, for rules that need them while Snakemake plans the jobs. Included by
# workflow/snakefile after config_checks.py.
#   mapping_table(sample)          (header, rows), all of it text; None when the file does not exist
#   mapping_key(sample, columns)   a short text that changes when the samples, or their values in these columns, change
# mapping_key() is for the params of a rule whose script reads the mapping file, so that its results follow an edit of the
# file. The file is not an input of those rules: as an input, an edit of any column would run them again, and with them
# everything made from their results (distances, networks, spike-ins). Snakemake compares a param by its value, which it
# records with the results and works out again just before the job runs (7.32.4: persistence.py, scheduler.py). So a
# mapping file that is written in the same run, such as data/{sample}_decontam.txt, counts as it is by then.
import csv
import hashlib
import os
import re

_mapping_tables = {}   # path: ((size, time of the last change), (header, rows), the same as the bytes of the file are)


def _cell_text(cell):
    """A cell that is not in UTF-8 is read as Windows-1252, as read_mapping() does it (utf8_text() in model_utils.R)."""
    raw = cell.encode("utf-8", "surrogateescape")
    try:
        return raw.decode("utf-8")
    except UnicodeDecodeError:
        return raw.decode("cp1252", "replace")


def mapping_table(sample, raw=False):
    """The mapping file as read_mapping() (workflow/scripts/model_utils.R) reads it, but with every cell as text. The first
    column holds the sample IDs. Left out are the rows below the header whose first cell begins with # (QIIME 2's #q2:types)
    and the other columns without a name. A missing value is as the file has it, "" or "NA". The lists are kept for the next
    call: do not change them. With raw=True, a byte that is not UTF-8 stays different from every letter."""
    path = "data/%s.txt" % sample
    try:
        stat = os.stat(path)
    except FileNotFoundError:
        return None
    state = (stat.st_size, stat.st_mtime_ns)
    if path not in _mapping_tables or _mapping_tables[path][0] != state:
        with open(path, newline="", encoding="utf-8-sig", errors="surrogateescape") as file:
            lines = [line for line in csv.reader(file, delimiter="\t") if line] or [[]]
        named = [i for i, name in enumerate(lines[0]) if i == 0 or name.strip()]
        header = [lines[0][i] for i in named]
        rows = [[line[i] if i < len(line) else "" for i in named] for line in lines[1:] if not line[0].startswith("#")]
        text = ([_cell_text(cell) for cell in header], [[_cell_text(cell) for cell in row] for row in rows])
        _mapping_tables[path] = (state, text, (header, rows))
    return _mapping_tables[path][2 if raw else 1]


def mapping_key(sample, columns):
    """The sample IDs and the names and values of `columns` (a list of names, or one name), in the order of the file, as a short hash:
    the order of the rows decides the names of the comparisons. A column can also be given in R's spelling, as the scripts take
    it (my.group for the header "my group", X6MWT for "6MWT": make.names()). A column that is not in the file counts as absent.
    It never stops the run: a missing or unreadable file, or a missing column, is for the job to report."""
    try:
        table = mapping_table(sample, raw=True)   # the older scripts read Windows-1252 with wrong letters: when the file is saved as UTF-8, their results must be made again
        if table is None:
            return "no mapping file"
        header, rows = table
        names = mapping_table(sample)[0]   # as text, so that a name with an accent is found
        spelled = [re.sub(r"[^\w.]", ".", name if re.match(r"[^\W\d_]|\.(?!\d)", name) else "X" + name) for name in names]
        key = [[row[0] for row in rows]]
        for name in sorted({str(c) for c in ([columns] if isinstance(columns, str) else columns) if c}):
            at = names.index(name) if name in names else spelled.index(name) if name in spelled else None
            key.append([name, None if at is None else [header[at]] + [row[at] for row in rows]])
        return hashlib.sha256(repr(key).encode("utf-8", "replace")).hexdigest()[:12]
    except Exception:
        return "unreadable mapping file"
