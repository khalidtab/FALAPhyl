# Parse-time checks of the model formulas in the config (beta_models, alpha_models, clinical_association): what the
# text alone shows, so that Snakemake stops before any job. The R validator (validate_formula() in
# workflow/scripts/model_utils.R) makes every other check, with the data. Included by workflow/snakefile, before the
# rule files that use it (beta_models.smk, alpha_lmm.smk, clinical.smk).
import re

FORMULA_SMOOTHS = ("s", "te", "ti", "t2", "lo")
FORMULA_ENGINES = {"beta": "adonis2 and the constrained ordinations", "alpha": "lm and lmer", "clinical": "MaAsLin 3"}


def formula_text(value, where):
    """The formula as one line of text ("" when unset), or WorkflowError when YAML did not read a string."""
    if isinstance(value, bool):
        kind = "true or false"
    elif isinstance(value, (int, float)):
        kind = "a number"
    elif isinstance(value, (list, tuple)):
        kind = "a list"
    elif isinstance(value, dict):
        kind = "a mapping"
    elif value is None or isinstance(value, str):
        kind = None
    else:
        kind = "a %s" % type(value).__name__
    if kind:
        raise WorkflowError("%s has formula %s, which YAML read as %s; write the formula in double quotes, "
                            'e.g. formula: "condition + age".' % (where, value, kind))
    out, q, i, s = [], "", 0, value or ""
    while i < len(s):                      # line breaks outside quotes and backticks become spaces (YAML | and >)
        c = s[i]
        if q:
            out.append(c)
            if c == "\\" and q != "`" and i + 1 < len(s):
                out.append(s[i + 1]); i += 2; continue
            if c == q:
                q = ""
        elif c in "\"'`":
            q = c; out.append(c)
        else:
            out.append(" " if c in "\r\n\t" else c)
        i += 1
    return "".join(out).strip()


def _formula_tokens(s):
    """(kind, text, position) as R's parser reads them: word, name (backticked), string, op. Raw strings, quoted strings,
    backticked names, %op% operators and comments (from # to the end of the line, as one op token '#...') are one token."""
    i = 0
    while i < len(s):
        c = s[i]
        if c.isspace():
            i += 1; continue
        raw = re.match(r"""[rR](["'])(-*)([(\[{])""", s[i:]) if (i == 0 or not re.match(r"[\w.]", s[i - 1])) else None
        if raw:
            end = {"(": ")", "[": "]", "{": "}"}[raw.group(3)] + raw.group(2) + raw.group(1)
            j = s.find(end, i + raw.end())
            j = len(s) if j < 0 else j + len(end)
            yield ("string", s[i:j], i); i = j; continue
        if c in "\"'`":
            j = i + 1
            while j < len(s) and s[j] != c:
                j += 2 if s[j] == "\\" else 1
            yield ("name" if c == "`" else "string", s[i:j + 1], i); i = j + 1; continue
        if c == "#":
            j = s.find("\n", i)
            j = len(s) if j < 0 else j
            yield ("op", s[i:j], i); i = j; continue
        if c == "%":
            j = s.find("%", i + 1)
            j = len(s) if j < 0 else j + 1
            yield ("op", s[i:j], i); i = j; continue
        m = re.match(r"(?:[^\W\d]|\.)[\w.]*(:::?(?:[^\W\d]|\.)[\w.]*)?", s[i:])   # [^\W\d]: a letter of any alphabet
        if m:
            yield ("word", m.group(), i); i += m.end(); continue
        m = re.match(r"\|\||&&|[0-9.]+(e[-+]?[0-9]+)?L?|.", s[i:])
        yield ("op", m.group(), i); i += m.end()


def _formula_close(text, start):
    """Position just after the bracket that closes the one at text[start] ('('), or len(text)."""
    depth = 0
    for k, t, p in _formula_tokens(text[start:]):
        depth += {"(": 1, ")": -1}.get(t, 0)
        if depth == 0:
            return start + p + 1
    return len(text)


def _formula_first_arg(inner):
    """The first argument of a call, given the text between its brackets."""
    depth = 0
    for k, t, p in _formula_tokens(inner):
        depth += {"(": 1, ")": -1, "[": 1, "]": -1}.get(t, 0)
        if t == "," and depth == 0:
            return inner[:p].strip()
    return inner.strip()


def _formula_call_name(tok):
    """The function name of a call token as written: backticks and quotes removed, a namespace (vegan::) dropped"""
    k, t, p = tok
    name = t[1:-1] if k in ("name", "string") and len(t) >= 2 else t
    return re.split(r":::?", name)[-1]


# R's reserved words: constants and keywords, which are not variables (R's all.vars() leaves them out)
_FORMULA_RESERVED = {"TRUE", "FALSE", "NULL", "NA", "NA_integer_", "NA_real_", "NA_complex_", "NA_character_", "Inf", "NaN",
                     "if", "else", "repeat", "while", "function", "for", "in", "next", "break"}


def _formula_and(names):
    """'a', 'a and b', 'a, b and c' (and_list() of model_utils.R)"""
    return names[0] if len(names) < 2 else "%s and %s" % (", ".join(names[:-1]), names[-1])


def _formula_blocks_hint(group):
    """The advice for a random effect in a beta formula, given the text of its grouping, as validate_formula() gives it
    (random_hint() in model_utils.R): blocks takes one mapping column, so the grouping is named only when it is one column,
    as it is written under blocks (without backticks); otherwise the example names its variables, as R's all.vars() does."""
    toks = list(_formula_tokens(group))
    if len(toks) == 1 and ((toks[0][0] == "word" and ":" not in toks[0][1] and toks[0][1] not in _FORMULA_RESERVED) or toks[0][0] == "name"):
        return "For repeated measures set blocks: %s instead" % toks[0][1].strip("`")
    names = []
    for i, (k, t, p) in enumerate(toks):
        nxt = [tt for kk, tt, q in toks[i + 1:i + 3]]
        if k not in ("word", "name") or nxt[:1] == ["("] or (nxt[:1] == ["="] and nxt[1:2] != ["="]):   # a function, an argument's name
            continue
        for v in ([t[1:-1]] if k == "name" else [v for v in re.split(r":::?", t) if v not in _FORMULA_RESERVED]):
            if v not in names:
                names.append(v)
    hint = "For repeated measures set blocks instead, which takes one mapping column"
    if len(names) > 1:
        return hint + ": e.g. a column that combines %s, made in the mapping file" % _formula_and(names)
    return hint + (": e.g. a column made from %s in the mapping file" % names[0] if names else "")


def formula_problem(text, where, consumer):
    """The message for what the text alone shows is wrong in a formula of this consumer (beta, alpha or clinical), else
    None. where: e.g. "Config key beta_models: model 'main'"."""
    toks = list(_formula_tokens(text))
    for k, t, p in toks:
        if t.startswith("#"):
            return ("%s: the formula contains '#', and R ignores everything after it ('%s'). Remove the comment from the formula."
                    % (where, t.strip()))
        if t == "~":
            return "%s: give only the right-hand side of the formula, without '~' or a response, e.g. condition + age." % where
        if k == "word" and t == ".":
            return ("%s: '.' would stand for every other column of the mapping file, sample IDs, colours and free text included, "
                    "which no model can use. List the columns instead, e.g. condition + age." % where)
    top_bars, depth = [], 0                 # each '|' and '||' outside every bracket: (position, token)
    for k, t, p in toks:
        depth += {"(": 1, "[": 1, "{": 1, ")": -1, "]": -1, "}": -1}.get(t, 0)
        if t in ("|", "||") and depth == 0:
            top_bars.append((p, t))
    stack = []                              # open brackets: (position, True when it opens a function call)
    for n, (k, t, p) in enumerate(toks):
        prev = toks[n - 1] if n else None
        if t == "(":
            call = prev is not None and prev[0] in ("word", "name", "string")
            stack.append((p, call))
            if not call:
                continue
            if prev[0] in ("name", "string") and "\\" in prev[1]:
                return ("%s: %s(...) names a function with an escape; write the function's name without escapes, e.g. log(age)."
                        % (where, prev[1]))
            name = _formula_call_name(prev)
            ns = re.match(r"([\w.]+):::?", prev[1].strip("`\"'"))
            if name in FORMULA_SMOOTHS and not (ns and ns.group(1) in ("base", "stats", "splines")):
                end = _formula_close(text, p)
                arg = _formula_first_arg(text[p + 1:end - 1])
                return ("%s: %s is a smooth term of mgcv, which %s cannot fit; use a spline basis such as "
                        "splines::ns(%s, 3), or poly(%s, 2)." % (where, text[prev[2]:end].strip(), FORMULA_ENGINES[consumer], arg, arg))
            top = not any(c for _, c in stack[:-1])   # R reads offset() as an offset only as a term, not inside a call
            if consumer == "beta" and name == "offset" and top:
                return ("%s: %s has no effect in adonis2, dbRDA, RDA or CCA (vegan ignores offsets); remove it from "
                        "the formula." % (where, text[prev[2]:_formula_close(text, p)].strip()))
            if consumer == "clinical" and name == "offset" and top:
                return ("%s: %s cannot be used in a clinical_association formula: MaAsLin 3 adds the same offset to its "
                        "abundance model (log2 scale) and its prevalence model (log-odds scale), so it cannot mean the same "
                        "thing in both. Put the column in as a covariate." % (where, text[prev[2]:_formula_close(text, p)].strip()))
        elif t == ")" and stack:
            stack.pop()
        elif t in ("|", "||") and consumer == "beta" and not any(c for _, c in stack):
            # R reads a | b | c as (a | b) | c, and a '|' outside every bracket as the top of the formula: the grouping is
            # what follows the last '|' outside every bracket, or else the last '|' at this depth of these brackets, up to
            # the bracket that closes them. The text shown is the innermost '(' around the '|', or the whole formula when
            # there is none (a '|' inside [ ] or { } only, as in {1 | subject_ID}, which lme4 also reads as a random effect)
            if top_bars:
                start, end = 0, len(text)
                (bp, bt), gend = top_bars[-1], len(text)
            else:
                start, end = (stack[-1][0], _formula_close(text, stack[-1][0])) if stack else (0, len(text))
                (bp, bt), depth, gend = (p, t), 0, len(text)
                for kk, tt, q in toks[n + 1:]:
                    if tt in ("(", "[", "{"):
                        depth += 1
                    elif tt in (")", "]", "}"):
                        depth -= 1
                        if depth < 0:
                            gend = q
                            break
                    elif tt in ("|", "||") and depth == 0:
                        bp, bt = q, tt
            group = text[bp + len(bt):gend]
            return ("%s: '%s' is a random effect (lme4 syntax), which adonis2 and the constrained ordinations cannot fit. "
                    "%s; for the logical 'or' of two conditions write I(a | b)." % (where, text[start:end].strip(), _formula_blocks_hint(group)))
    return None


def formula_check(value, where, consumer):
    """formula_text() and formula_problem() together: the one-line formula, or WorkflowError."""
    text = formula_text(value, where)
    problem = formula_problem(text, where, consumer) if text else None
    if problem:
        raise WorkflowError(problem)
    return text
