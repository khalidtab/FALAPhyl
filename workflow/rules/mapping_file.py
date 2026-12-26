# The mapping files data/{sample}.txt, for rules that need them while Snakemake plans the jobs. Included by
# workflow/snakefile after config_checks.py.
#   mapping_table(sample)          (header, rows), all of it text; None when the file does not exist
#   mapping_key(sample, columns)   a short text that changes when the samples, or their values in these columns, change
#   stray_quotes(sample)           the cells with a double quote that is not around the whole cell; for `mysample`, they stop the run here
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


# A cell in double quotes, with the ones inside it doubled. (?<![^\t\n]) is where a cell begins: after a tab or a line end, or at the start of the text
_WHOLE_CELL = re.compile(r'(?<![^\t\n])"[^"\t]*(?:""[^"\t]*)*"(?![^\t\n])')   # it can have line ends in it
_CELL_WITH_TABS = re.compile(r'(?<![^\t])"(?!\t(?:[^"]*\t)?")[^"]*(?:""[^"]*)*"(?![^\t])')   # the same within one line; it can have tabs in it, but not at both ends: these are two " that stand for the values above


def stray_quotes(sample):
    """(line, cell) for every cell of the mapping file with a double quote that is not around the whole cell: 6" tube, "deep" site, or a "
    that stands for the cell above. The scripts read such a cell in different ways, and most of them lose the samples between two of these
    quotes without a word. What Excel writes passes, as the scripts read it right: "6"" tube", also with a tab or with line ends in it. With
    both in one row, or with a tab in the header, the quotes could as well be stray ones with samples between them, so these count as stray.
    [] when there is none, and for a file that is left to the jobs: one that cannot be read, is in UTF-16 or has no tabs in its header. A
    script that writes values of the mapping file for another one must quote them again (pairwise_biom.R), or the other one must read them
    with quote = "" (read_design()). Then no value can have a tab or a line end in it: read_map() puts a space there."""
    try:
        with open("data/%s.txt" % sample, encoding="utf-8-sig", errors="surrogateescape") as file:
            text = file.read()   # with \n for every line end, also for those of Windows
    except OSError:
        return []
    header_tabs = _WHOLE_CELL.sub("", text).lstrip("\n").split("\n", 1)[0].count("\t")   # R leaves out empty lines before the header
    if not header_tabs or "\0" in text:
        return []
    found = []
    # without the cells that are right, but with the line ends in them: so the lines are numbered as in a text editor
    for number, line in enumerate(_WHOLE_CELL.sub(lambda cell: "\n" * cell.group().count("\n"), text).split("\n"), 1):
        if line.count("\t") > header_tabs:   # more cells than the header has: tabs can be in one of them
            line = _CELL_WITH_TABS.sub("", line)
        found += [(number, _cell_text(cell)) for cell in line.split("\t") if '"' in cell]
    return found


def _around_quote(cell):
    """The cell, for a message. Of a long one, only what is around its first double quote."""
    at = cell.index('"')
    return ("..." if at > 40 else "") + cell[max(0, at - 40):at + 40] + ("..." if len(cell) > at + 40 else "")


def _switched_on(tables, own):
    """For a message that sends the user to a new folder: the settings without which FALAPhyl does not make these tables from the table `own` there.
    README has the user switch the batch correction off after it."""
    settings = [text for ending, text in (("_decontam", "enabled: true under decontam"), ("_batchcorrected", "correct: true under batch")) if any(ending in table[len(own):] for table in tables)]
    return ", with %s in falaphyl.yaml (otherwise FALAPhyl does not make %s.biom again)" % (" and ".join(settings), ".biom and ".join(tables)) if tables else ""


def _stop_at_stray_quotes(samples):
    """WorkflowError when the mapping file of one of the samples has stray double quotes. decontam and the batch correction copy the rows
    of a mapping file, so for test_decontam, the file of test counts too. It comes first, as the user must correct it there."""
    for sample in samples:
        names = [str(sample)]
        while names[0].endswith(("_decontam", "_batchcorrected")):
            names.insert(0, names[0].rsplit("_", 1)[0])
        names = [name for name in names if os.path.exists("data/%s.txt" % name)]
        for name in names:
            found = stray_quotes(name)
            if not found:
                continue
            lines = ["line %d: %s" % (number, _around_quote(cell)) for number, cell in found[:5]]
            if len(found) > 5:
                lines.append("and %d more, the last one in line %d" % (len(found) - 5, found[-1][0]))
            message = ("Stray double quotes in the mapping file data/%s.txt:\n  %s\nThey can make samples disappear from the results, so FALAPhyl stops here.\n"
                       % (name, "\n  ".join(lines)))
            own = names[0]
            copies = [str(other) for other in samples if re.fullmatch(re.escape(own) + "(_decontam|_batchcorrected)+", str(other))]
            start = "into a new folder and start there" + _switched_on(copies, own)
            if name != own:   # a copy from before the user corrected the file, or one that an earlier version cut at a line end in a cell
                message += ("data/%s.txt has no stray double quotes. So if FALAPhyl made data/%s.txt from it, do not correct this copy, as samples can be missing from %s.biom. "
                            "Instead, copy %s.biom, %s.txt and falaphyl.yaml %s.\nIf you made data/%s.txt yourself: " % (own, name, name, own, own, start, name))
            elif own.endswith(("_decontam", "_batchcorrected")):   # it can be a copy too, in a folder without the file that it was made from
                message += ("If FALAPhyl made data/%s.txt, do not correct it, as samples can be missing from %s.biom. Instead, start in a new folder from the biom file and the "
                            "mapping file that it was made from%s. The rest of this message is for a file that you made yourself.\n"
                            % (own, own, _switched_on([own] + copies, re.sub("(_decontam|_batchcorrected)+$", "", own))))
            message += ("Write each value in one line and without double quotes, for example 6 inch tube. Where a \" stands for the value above, write that value. "
                        "Use a text editor, or correct your own spreadsheet and save it as a text file again: a spreadsheet program that opens this file can hide the samples between two of these quotes in one cell.")
            # Snakemake does not always see that earlier results are wrong: mapping_table() reads 6" tube as it is, so after the correction
            # the samples and the columns in use are the same as before. test_decontam.biom, which an earlier version made, can lack samples too
            if name == own and (os.path.isdir("data/tsv") or len(names) > 1):
                message += ("\nIf an earlier version of FALAPhyl made the results in this folder from this file, samples can be missing from them%s. "
                            "To make them again, copy %s.biom, the corrected %s.txt and falaphyl.yaml %s."
                            % (" and from %s.biom" % names[-1] if len(names) > 1 else "", own, own, start))
            raise WorkflowError(message)


_stop_at_stray_quotes(config.get("mysample") or [])   # a list by now, or a block (mysample: {test}) with the names as its keys
