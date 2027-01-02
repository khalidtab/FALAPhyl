# The mapping files data/{sample}.txt, for rules that need them while Snakemake plans the jobs. Included by
# workflow/snakefile after config_checks.py.
#   mapping_table(sample)          (header, rows), all of it text; None when the file does not exist
#   mapping_key(sample, columns)   a short text that changes when the samples, or their values in these columns, change
#   r_spelling(name)               the name of a column as the scripts with read.csv() know it
#   subjects_changed(cells)        do the models read these subjects in another way than the older versions did?
#   subjects_as_text(...)          the param of their rules that makes the results with such subjects again
#   stray_quotes(sample)           the cells with a double quote that is not around the whole cell; for `mysample`, they stop the run here
#   note_not_utf8()                a NOTE on every mapping file of `mysample` that is not in UTF-8, here and at the end of a run that stops
# mapping_key() is for the params of a rule whose script reads the mapping file, so that its results follow an edit of the
# file. The file is not an input of those rules: as an input, an edit of any column would run them again, and with them
# everything made from their results (distances, networks, spike-ins). Snakemake compares a param by its value, which it
# records with the results and works out again just before the job runs (7.32.4: persistence.py, scheduler.py). So a
# mapping file that is written in the same run, such as data/{sample}_decontam.txt, counts as it is by then.
import csv
import hashlib
import os
import re
import sys
import unicodedata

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
        if any("\0" in cell for cell in lines[0]):   # what filter_biom.R says: reference_levels and netcomi need the file before that job runs
            raise WorkflowError("The mapping file %s is not in UTF-8 (Excel's \"Unicode Text\" is UTF-16). Save the file as UTF-8 in a text editor." % path)
        named = [i for i, name in enumerate(lines[0]) if i == 0 or name.strip()]
        header = [lines[0][i].strip(" ") for i in named]   # R leaves out the spaces around a name
        rows = [[line[i] if i < len(line) else "" for i in named] for line in lines[1:] if not line[0].startswith("#")]
        text = ([_cell_text(cell) for cell in header], [[_cell_text(cell) for cell in row] for row in rows])
        _mapping_tables[path] = (state, text, (header, rows))
    return _mapping_tables[path][2 if raw else 1]


_R_WORDS = set("if else repeat while function for next break in TRUE FALSE NULL Inf NaN NA NA_integer_ NA_real_ NA_character_ NA_complex_".split())


def r_spelling(name):
    """The name of a column as read.csv() changes it (make.names()): my.group for "my group", X6MWT for "6MWT", repeat. for "repeat"."""
    name = "".join("-" if unicodedata.category(c) == "No" else c for c in name)   # \w takes signs such as ² and ½ for letters, R does not
    name = re.sub(r"[^\w.]", ".", name if re.match(r"[^\W\d_]|\.(?!\d)", name) else "X" + name)
    return name + "." if name in _R_WORDS else name


def mapping_key(sample, columns):
    """The sample IDs and the names and values of `columns` (a list of names, or one name), in the order of the file, as a short hash:
    the order of the rows decides the names of the comparisons. A column can also be given in R's spelling, as the scripts take
    it (r_spelling()). A column that is not in the file counts as absent.
    It never stops the run: a missing or unreadable file, or a missing column, is for the job to report."""
    try:
        table = mapping_table(sample, raw=True)   # the older scripts read Windows-1252 with wrong letters: when the file is saved as UTF-8, their results must be made again
        if table is None:
            return "no mapping file"
        header, rows = table
        names = mapping_table(sample)[0]   # as text, so that a name with an accent is found
        spelled = [r_spelling(name) for name in names]
        key = [[row[0] for row in rows]]
        for name in sorted({str(c) for c in ([columns] if isinstance(columns, str) else columns) if c}):
            at = names.index(name) if name in names else spelled.index(name) if name in spelled else None
            key.append([name, None if at is None else [header[at]] + [row[at] for row in rows]])
        return hashlib.sha256(repr(key).encode("utf-8", "replace")).hexdigest()[:12]
    except Exception:
        return "unreadable mapping file"


def subjects_changed(cells):
    """Do the scripts of the models find other subjects in these cells of a mapping file than the older versions, up to the first one of 2 January 2027? Where all cells were numbers, those versions compared them as
    numbers: 1.1 and 1.10 were one subject. Otherwise they took every cell as it is: "p7" and "p7 " were two. Now the names count, without the spaces around them (read_mapping() in
    model_utils.R); nothing, NA, and NaN among numbers are no subject."""
    cells = [None if cell in ("", "NA") else cell for cell in cells]
    plain = [cell and cell.strip(" \t\n\v\f\r") or None for cell in cells]   # as R reads a number: a cell with only a space has none
    missing = [cell and re.fullmatch("(?!NA)[-+]?[Nn][Aa][Nn]", cell) for cell in plain]   # type.convert() takes NaN and nan for numbers, but not NAN
    numbers = all(cell.isascii() and _RL_NUMBER.match(cell) for cell, nan in zip(plain, missing) if cell and not nan)   # reference_levels.py
    if numbers:
        cells = plain = [None if nan else cell for cell, nan in zip(plain, missing)]
    before = [cell and repr(float(cell)) for cell in plain] if numbers else cells
    now = [None if (cell or "").strip() in ("", "NA") else cell.strip() for cell in cells]
    pairs = set(zip(before, now))
    return any((a is None) != (b is None) for a, b in pairs) or len(pairs) > min(len(set(before)), len(set(now)))


def _formula_groupings(formula):
    """The names in the groupings of a model formula: behind the | of a random effect, and in strata(), Error() and cluster(). Others can be among them (the b of I(a | b)), which costs at most a rerun."""
    found, grouping, before = set(), [False], ""
    for kind, text, _ in _formula_tokens(formula):   # formula_scan.py
        if text == "(":
            grouping.append(grouping[-1] or before in ("strata", "Error", "cluster"))
        elif text == ")":
            grouping = grouping[:-1] or [False]
        elif text in ("|", "||"):
            grouping[-1] = True
        elif grouping[-1] and kind in ("word", "name"):
            found.add(text if kind == "word" else text[1:-1])
        before = text.split(":")[-1]
    return found


class _AsBefore:
    """A value that Snakemake neither records for a param nor compares, as it is of none of Python's own types (7.32.4: Persistence._params())."""
    def __repr__(self):   # in the report
        return "as before"


def subjects_as_text(sample, columns=(), formulas=()):
    """The param `subjects` of a job whose script reads the mapping file with read_mapping(groups = ). When the job groups by a column with other subjects than before (subjects_changed()),
    one of `columns` or one in a grouping of `formulas`, its finished results are made again, and no other ones. For a table that an earlier job makes (test_decontam), the file of the original
    table counts too, as its own one may not be there yet."""
    wanted = {str(name).strip() for name in columns if name} | {name for formula in formulas if formula for name in _formula_groupings(str(formula))}
    for own in _with_originals(sample):
        try:
            header, rows = mapping_table(own)
            spelled = [r_spelling(name) for name in header]
            at = {i for name in wanted for i in ([header.index(name)] if name in header else [i for i, other in enumerate(spelled) if other == r_spelling(name)])}   # as read_mapping() finds them
            if any(subjects_changed([row[i] for row in rows]) for i in at):
                return "as text"
        except Exception:   # the job says what is wrong with the file
            pass
    return _AsBefore()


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


def _with_originals(sample):
    """The name of the sample, after those that it is made from: decontam and the batch correction copy the rows of a mapping file, so for
    test_decontam, the file of test counts too. It comes first, as the user must correct it there. Only the ones that have a mapping file."""
    names = [str(sample)]
    while names[0].endswith(("_decontam", "_batchcorrected")):
        names.insert(0, names[0].rsplit("_", 1)[0])
    return [name for name in names if os.path.exists("data/%s.txt" % name)]


def _around(cell, sign='"'):
    """The cell, for a message. Of a long one, only what is around the first match of `sign`, a regular expression."""
    at = re.search(sign, cell).start()
    return ("..." if at > 40 else "") + cell[max(0, at - 40):at + 40] + ("..." if len(cell) > at + 40 else "")


def _switched_on(tables, own):
    """For a message that sends the user to a new folder: the settings without which FALAPhyl does not make these tables from the table `own` there.
    README has the user switch the batch correction off after it."""
    settings = [text for ending, text in (("_decontam", "enabled: true under decontam"), ("_batchcorrected", "correct: true under batch")) if any(ending in table[len(own):] for table in tables)]
    return ", with %s in falaphyl.yaml (otherwise FALAPhyl does not make %s.biom again)" % (" and ".join(settings), ".biom and ".join(tables)) if tables else ""


def _stop_at_stray_quotes(samples):
    """WorkflowError when the mapping file of one of the samples, or one that it is made from, has stray double quotes."""
    for sample in samples:
        names = _with_originals(sample)
        for name in names:
            found = stray_quotes(name)
            if not found:
                continue
            lines = ["line %d: %s" % (number, _around(cell)) for number, cell in found[:5]]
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


def note_not_utf8():
    """Excel can save a text file in the encoding of the computer. Several scripts stop at an accent or a sign in such a file, and R's message does not
    say why. The others read it as Windows-1252, so the letters can be wrong when it is another one. The snakefile calls this again when a run
    stops, as a user reads its last lines. A file in UTF-16 is left to filter_biom.R, which stops and says so."""
    for name in dict.fromkeys(name for sample in config.get("mysample") or [] for name in _with_originals(sample)):
        try:
            with open("data/%s.txt" % name, encoding="utf-8", errors="surrogateescape") as file:
                text = file.read()
        except OSError:
            continue
        cells = [(number, cell) for number, line in enumerate(text.split("\n"), 1) for cell in line.split("\t") if re.search("[\udc80-\udcff]", cell)]
        if cells and "\0" not in text:
            print("NOTE: the mapping file data/%s.txt is not in UTF-8 (line %d: %s). Excel can save a text file this way. With accents or signs such as \u00b5, \u00b0, \u2013 or \u2019 "
                  "in it, also in a column that you do not use, some targets stop with an unclear message such as \"invalid multibyte string\", some tables lose "
                  "comparisons, and some tables and plots have wrong letters or cannot be opened. Save the file as UTF-8 in a text editor, and check its accents and signs there." % (name, cells[0][0], _around(_cell_text(cells[0][1]), "[^ -~]")), file=sys.stderr)


_stop_at_stray_quotes(config.get("mysample") or [])   # a list by now, or a block (mysample: {test}) with the names as its keys
note_not_utf8()
