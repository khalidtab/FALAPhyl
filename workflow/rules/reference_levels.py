# Config key reference_levels (Task 11e): the reference (baseline) level of mapping-file columns, for every analysis
# that fits or compares their groups. Read and checked once, at parse time: included by workflow/snakefile after
# mapping_file.py (mapping_table()) and formula_scan.py (_formula_tokens()), and before the rule files. The R scripts
# check the level again on the samples each job uses (reference_order() in workflow/scripts/model_utils.R).
#   REFERENCE_LEVELS                       {column: level}, both text; {} without the key
#   reference_arg(columns=(), formulas=()) the --reference_levels value of one job ("" when it uses no listed column)
import datetime
import os
import re
import sys
from urllib.parse import quote as _url_quote

_RL_KEY = "Config key reference_levels"
_RL_EG = 'e.g. reference_levels: {condition: "healthy", smoking: "no"}'
_RL_BLOCK = '\n  reference_levels:\n       %s: "%s"'
_RL_YAML_WORDS = ("y", "n", "yes", "no", "on", "off", "true", "false", "null", "~")


def _rl_kind(x):
    if isinstance(x, bool):
        return "the boolean %s" % str(x).lower()
    if isinstance(x, (int, float)):
        return "the number %r" % x
    if isinstance(x, (datetime.date, datetime.datetime)):
        return "the date %s" % x
    return "a %s" % type(x).__name__


def _rl_key(col):
    """A column name as YAML needs it in a message's example."""
    if re.match(r"^[A-Za-z_][\w.]*$", col) and col.lower() not in _RL_YAML_WORDS:
        return col
    return '"%s"' % col.replace('"', '\\"')


def _reference_levels(value):
    """The key as {column: level}, both text ({} when unset), or WorkflowError. A column whose level is null or "" has no
    reference (how a later config file unsets a column that an earlier one lists). Every level that YAML did not read as
    text is refused, to be written in quotes: YAML 1.1 reads no, yes, on, off, true and false as true or false, and 010,
    1:30, 0x1A or 1_000 as numbers whose text is not the one written (--config gives text throughout)."""
    if value is None or (isinstance(value, str) and value.strip() in ("", "null", "Null", "NULL", "~")):
        return {}                                   # --config reference_levels=null gives the text 'null'
    if isinstance(value, str) and ":" in value:
        a, b = [t.strip() for t in value.split(":", 1)]
        if re.search(r":\s", value):               # 'condition: B' in quotes (on the command line it is a mapping)
            raise WorkflowError("%s: '%s' is one piece of text, because it is in quotes. Remove the quotes and put the column "
                                "on its own indented line:%s" % (_RL_KEY, value, _RL_BLOCK % (_rl_key(a), b)))
        raise WorkflowError("%s: '%s' is one piece of text. Write a space after the colon and put the column on its own "
                            "indented line:%s\n(on the command line: --config 'reference_levels={%s: \"%s\"}')"
                            % (_RL_KEY, value, _RL_BLOCK % (_rl_key(a), b), _rl_key(a), b))
    if not isinstance(value, dict):
        raise WorkflowError("%s must be a mapping of mapping-file columns to their reference level, %s; it is %r."
                            % (_RL_KEY, _RL_EG, value))
    out = {}
    for col, lev in value.items():
        if isinstance(col, bool):
            raise WorkflowError("%s: YAML read a column name as %s; write the column name in quotes, e.g. \"yes\": \"no\" "
                                "(YAML reads yes, no, on, off, true and false without quotes as true or false)."
                                % (_RL_KEY, _rl_kind(col)))
        if not isinstance(col, str):
            raise WorkflowError("%s: YAML read a column name as %s; write the column name in quotes, exactly as the "
                                "mapping file has it." % (_RL_KEY, _rl_kind(col)))
        if not col.strip() or "\t" in col or "\n" in col or "\r" in col:
            raise WorkflowError("%s: the column name %r is blank or holds a tab or a line break. If it is like "
                                "this in the mapping file, write it in one line and without tabs, there and in falaphyl.yaml." % (_RL_KEY, col))
        if (lev is None or lev == "") and ":" in col:
            a, b = col.split(":", 1)
            raise WorkflowError("%s: '%s' has no level; write a space after the colon, e.g. {%s: \"%s\"}."
                                % (_RL_KEY, col, a, b))
        if lev is None or lev == "":
            print("%s: column '%s' has no level (null or \"\"), so it keeps the usual order of its levels."
                  % (_RL_KEY, col), file=sys.stderr)
            continue
        if isinstance(lev, (list, tuple, dict)):
            raise WorkflowError("%s: the level of column '%s' is %s; give one level, the reference, e.g. %s: \"healthy\" "
                                "(the other levels keep their usual order)."
                                % (_RL_KEY, col, "a list" if isinstance(lev, (list, tuple)) else "a mapping", _rl_key(col)))
        if not isinstance(lev, str):
            hint = (', e.g. %s: "%s" (or "%s" or "%s"; YAML reads yes, no, on, off, true and false without quotes as true or '
                    'false)' % ((_rl_key(col),) + (("yes", "true", "on") if lev else ("no", "false", "off")))) \
                if isinstance(lev, bool) else \
                   " (without quotes YAML reads 010 as 8, 1:30 as 90 and 1.50 as 1.5)" if isinstance(lev, (int, float)) else ""
            raise WorkflowError("%s: YAML read the level of column '%s' as %s; write the level in quotes, exactly as the "
                                "mapping file has it%s." % (_RL_KEY, col, _rl_kind(lev), hint))
        if not lev.strip() or "\t" in lev or "\n" in lev or "\r" in lev:
            raise WorkflowError("%s: the level %r of column '%s' is blank or holds a tab or a line break. If it is like "
                                "this in the mapping file, write it in one line and without tabs, there and in falaphyl.yaml."
                                % (_RL_KEY, lev, col))
        if lev == "NA":
            raise WorkflowError("%s: the level of column '%s' is NA, which every reader of the mapping file takes as a "
                                "missing value, so it cannot be a reference." % (_RL_KEY, col))
        out[col] = lev
    return out


_RL_TF = {"T": True, "TRUE": True, "True": True, "true": True, "F": False, "FALSE": False, "False": False, "false": False}
_RL_NUMBER = re.compile(r"^\s*[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?\s*$")


def _rl_matches(values, level):
    """Whether `level` names one of `values` (the cells of a mapping-file column, missing values left out) as the R
    scripts read the column: exactly as text; by value when every cell is a number (01 is 1); as TRUE or FALSE when every
    cell is one of R's spellings of them (T, TRUE, True, true; F, FALSE, False, false)."""
    if level in values:
        return True
    if values and all(v in _RL_TF for v in values):
        return level in _RL_TF and any(_RL_TF[v] == _RL_TF[level] for v in values)
    if values and all(_RL_NUMBER.match(v) for v in values):
        return bool(_RL_NUMBER.match(level)) and any(float(v) == float(level) for v in values)
    return False


def _reference_mapping_check(refs, samples, groups):
    """WorkflowError when a listed column is in none of the mapping files data/<sample>.txt that exist, or when its level
    is a value of the column in none of the files that have it (a misspelt column or level would otherwise reach the
    jobs), or when `groups` (config key group) has the column in R's spelling, as diff and paired_diff know it: they would
    leave its reference level out. A file that does not exist is skipped: data/<x>_decontam.txt, which decontam writes, is read through
    data/<x>.txt until then. Whether each job's samples have the level, the R scripts check."""
    samples = [samples] if isinstance(samples, str) else list(samples)
    files = []
    for s in samples:
        path = "data/%s.txt" % s
        if not os.path.exists(path) and str(s).endswith("_decontam"):
            path = "data/%s.txt" % str(s)[:-len("_decontam")]
        if os.path.exists(path) and path not in files:
            files.append(path)
    if not refs or not files:
        return
    tables = {}
    for f in files:                                 # as the scripts read it: without # rows and columns without a name
        header, rows = mapping_table(f[len("data/"):-len(".txt")])
        tables[f] = ([c.strip() for c in header], rows)
    for col, lev in refs.items():
        have = [f for f in files if col in tables[f][0]]
        if not have:
            names = sorted({c for f in files for c in tables[f][0][1:]})
            near = [c for c in names if c.lower() == col.lower() or c.replace(" ", "") == col.replace(" ", "")]
            raise WorkflowError("%s names column '%s', which is not in the mapping file%s %s%s; %s columns are: %s."
                                % (_RL_KEY, col, "s" if len(files) > 1 else "", ", ".join(files),
                                   " (did you mean '%s'?)" % near[0] if near else "", "their" if len(files) > 1 else "its",
                                   ", ".join(names)))
        as_r = r_spelling(col)                      # run.batch for run-batch; when a file has both columns, or the key both names with this level, group names the other one
        if as_r != col and as_r in groups and refs.get(as_r) != lev and any(as_r not in tables[f][0] for f in have):
            raise WorkflowError("%s names column '%s', and `group` names it '%s', so diff and paired_diff would not use its reference level. Give this column a name of "
                                "letters, digits, . and _ in the mapping file, which begins with a letter and is not one of R's own words, such as repeat or function, and write this name in both keys." % (_RL_KEY, col, as_r))
        values = set()
        for f in have:
            header, rows = tables[f]
            i = header.index(col)
            cells = {r[i] for r in rows if len(r) > i and r[i] not in ("", "NA")}
            if _rl_matches(cells, lev):
                break
            values |= cells
        else:
            numbers = all(_RL_NUMBER.match(v) for v in values)
            shown = sorted(values, key=float) if numbers else sorted(values)
            near = [v for v in shown if v.lower() == lev.lower() or v.strip() == lev.strip()]
            text = not numbers and not all(v in _RL_TF for v in values)
            raise WorkflowError("%s: column '%s' has no value '%s' in the mapping file%s %s (%s).%s"
                                % (_RL_KEY, col, lev, "s" if len(have) > 1 else "", ", ".join(have),
                                   "%s values: %s" % ("their" if len(have) > 1 else "its", ", ".join(shown[:20]) + (", ..." if len(shown) > 20 else ""))
                                   if values else "it has no values",
                                   (" Values are matched exactly, spaces and case included: did you mean '%s'?" % near[0]) if near
                                   else " Values are matched exactly, spaces, line breaks and case included." if text and values else ""))


REFERENCE_LEVELS = _reference_levels(config.get("reference_levels"))
_reference_mapping_check(REFERENCE_LEVELS, config.get("mysample") or [], config_list(config.get("group")))


def reference_arg(columns=(), formulas=()):
    """The --reference_levels value of one job: the listed columns it uses, each with its reference level, as URL-encoded
    column=level pairs each followed by '&' (optparse drops a trailing '='); "" when it uses none. `columns`: column
    names; `formulas`: formula texts, whose words and backticked names count as columns (11d's tokenizer: a function
    named like a listed column only adds that column, which costs at most a rerun)."""
    used = {c for c in columns if c}
    for f in formulas:
        if isinstance(f, str):
            used.update(t if k == "word" else t[1:-1].replace("\\`", "`") for k, t, _ in _formula_tokens(f) if k in ("word", "name"))
    return "".join("%s=%s&" % (_url_quote(c, safe=""), _url_quote(REFERENCE_LEVELS[c], safe=""))
                   for c in sorted(used) if c in REFERENCE_LEVELS)
