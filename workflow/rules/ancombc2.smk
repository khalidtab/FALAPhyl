# ANCOM-BC2 (ANCOMBC::ancombc2, ANCOMBC 2.16.0), Task 12.
#  1. The module: one ancombc2() fit per sample and analysis listed under config key ancombc2, with every argument of
#     ancombc2(), every output as a table, the vignette's plots and two checks on the user's data. Off while the list is
#     empty or absent: the target "ancombc2" then resolves to nothing.
#  2. abc2 in DA_tests and paired_DA_tests: the settings of config key abc2 (all optional; without the block abc2 runs
#     as before) and the code abc2r (abc2 with p = 1 for taxa that fail the sensitivity analysis). Own rules, preferred by
#     ruleorder for the codes abc2 and abc2r only, so the other methods' jobs and results stay as they are.

import json as _abc2_json
import math as _abc2_math
import re as _abc2_re
import os as _abc2_os
import datetime as _abc2_dt

ABC2_P_ADJ = ["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"]   # stats::p.adjust.methods
ABC2_TAX_LEVELS = ["feature", "kingdom", "phylum", "class", "order", "family", "genus", "species"]

def _abc2_kind(v):
    return ("true or false" if isinstance(v, bool) else "a number" if isinstance(v, (int, float)) else
            "a date" if isinstance(v, _abc2_dt.date) else
            "a list" if isinstance(v, list) else "a block" if isinstance(v, dict) else "empty" if v is None else "text")

def _abc2_show(v):
    # a value of the config in a message, its letters as they are written there (not \u00f6): YAML reads 2024-12-15 as a
    # date, which json.dumps writes only with default=str, and as a key of a block not even then
    def plain(x):
        if isinstance(x, dict):
            return {(k if k is None or isinstance(k, (str, int, float, bool)) else str(k)): plain(y) for k, y in x.items()}
        return [plain(y) for y in x] if isinstance(x, list) else x
    return _abc2_json.dumps(plain(v), default=str, ensure_ascii=False)

def _abc2_fail(where, text):
    raise WorkflowError("%s%s" % (where, text))

def _abc2_bool(where, key, v):
    if not isinstance(v, bool):
        _abc2_fail(where, "%s must be true or false, not %s." % (key, _abc2_show(v)))

def _abc2_finite(v):
    # a number that the jobs can read: YAML's .inf and .nan are numbers too, but R's jsonlite cannot read them
    return isinstance(v, (int, float)) and not isinstance(v, bool) and _abc2_math.isfinite(v)

def _abc2_num(where, key, v, lo=None, hi=None, whole=False, lo_open=False):
    ok = _abc2_finite(v) and (not whole or float(v).is_integer())
    ok = ok and (lo is None or (v > lo if lo_open else v >= lo)) and (hi is None or v <= hi)
    if not ok:
        what = ("a whole number" if whole else "a number") + \
               ("" if lo is None else (" above %g" if lo_open else " of at least %g") % lo) + ("" if hi is None else " and at most %g" % hi)
        text = ""
        if isinstance(v, str):
            try:
                float(v)
                text = " (YAML reads a number such as 1e-5 as text: write 0.00001 or 1.0e-5)"
            except ValueError:
                pass
        _abc2_fail(where, "%s must be %s, not %s%s." % (key, what, _abc2_show(v), text))

def _abc2_formula(where, key, v, example):
    if not isinstance(v, str):
        _abc2_fail(where, "%s %s was read by YAML as %s; write the formula in double quotes, e.g. %s: \"%s\"."
                   % (key, _abc2_show(v), _abc2_kind(v), key, example))
    if "#" in v:
        _abc2_fail(where, "%s contains '#', and R ignores everything after it ('%s'). Remove the comment from the formula." % (key, v[v.index("#"):]))
    if "~" in v:
        _abc2_fail(where, "%s: give only the right-hand side of the formula, without '~' or a response, e.g. %s: \"%s\"." % (key, key, example))
    # one space for several and for line ends, but not in quotes: a name in backticks stays as the mapping file has it
    return _abc2_re.sub(r"""(`[^`]*`|"[^"]*"|'[^']*')|\s+""", lambda m: m.group(1) or " ", v).strip()

def _abc2_yaml(v):
    # a value as YAML reads it back: numbers with a decimal point (YAML reads 1e-05 as text), true/false, {key: value}
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, float):
        t = ("%.10f" % v).rstrip("0")
        return t + "0" if t.endswith(".") else t
    if isinstance(v, dict):
        return "{" + ", ".join("%s: %s" % (k, _abc2_yaml(x)) for k, x in v.items()) + "}"
    return _abc2_show(v)

def _abc2_block(where, key, v, defaults):
    # a control list: keys of the defaults only; a key given replaces only that key (ancombc2() needs complete control lists)
    if v is None:
        v = {}
    if not isinstance(v, dict):
        _abc2_fail(where, "%s must be a block such as %s: %s, not %s." % (key, key, _abc2_yaml(defaults), _abc2_show(v)))
    for k in v:
        if k not in defaults:
            _abc2_fail(where, "%s: unknown setting '%s'. Its settings are: %s." % (key, k, ", ".join(defaults)))
    out = dict(defaults)
    out.update(v)
    return out

def _abc2_lme_control(where, v):
    if v is None:
        return {}
    if not isinstance(v, dict) or any(isinstance(x, (dict, list)) or (isinstance(x, float) and not _abc2_finite(x)) for x in v.values()) or not all(isinstance(k, str) for k in v):
        _abc2_fail(where, "lme_control must be a block of lme4::lmerControl() arguments with single values, e.g. lme_control: {optimizer: Nelder_Mead}, not %s." % _abc2_show(v))
    return dict(v)

# ---- 1. the module ---------------------------------------------------------------------------------------------------
ANCOMBC2_DEFAULTS = {
    "fix_formula": "", "rand_formula": "", "group": "", "levels": [], "tax_level": "feature",
    "p_adj_method": "holm", "alpha": 0.05, "prv_cut": 0.10, "lib_cut": 0, "s0_perc": 0.05, "pseudo": 0,
    "pseudo_sens": True, "conservative": True, "struc_zero": False, "neg_lb": False,
    "global": False, "pairwise": False, "dunnet": False, "trend": False, "n_cl": 1, "verbose": True,
    "iter_control": {"tol": 0.01, "max_iter": 20, "verbose": False},
    "em_control": {"tol": 0.00001, "max_iter": 100},
    "lme_control": {},
    "mdfdr_control": {"fwer_ctrl_method": "holm", "B": 100},
    "trend_control": {"B": 100, "contrasts": {}},
    "null_permutations": 0, "null_variable": "", "compare_conservative": False,
}
ANCOMBC2_HINTS = {
    "data": "FALAPhyl gives ancombc2() the sample's feature table",
    "meta_data": "FALAPhyl gives ancombc2() the sample's mapping file",
    "aggregate_data": "set tax_level: FALAPhyl then sums the features into taxa itself",
    "taxa_are_rows": "FALAPhyl gives ancombc2() taxa as rows",
    "assay_name": "FALAPhyl gives ancombc2() a count matrix, not a TreeSummarizedExperiment",
    "assay.type": "FALAPhyl gives ancombc2() a count matrix, not a TreeSummarizedExperiment",
    "rank": "use tax_level", "dunnett": "the setting is spelled dunnet, as in ancombc2()",
    "formula": "use fix_formula", "random": "use rand_formula", "reference": "list the group's levels under levels, reference first, or set reference_levels: {<group>: <value>}",
}

def _ancombc2_analysis(a, seen):
    if not isinstance(a, dict):
        raise WorkflowError("Config key ancombc2: each entry must be an analysis (a block with name, fix_formula, ...), not %s." % _abc2_show(a))
    name = a.get("name")
    if name is None or name == "":
        raise WorkflowError("Config key ancombc2: each analysis needs a name, e.g. name: main.")
    if isinstance(name, bool):
        raise WorkflowError("Config key ancombc2: YAML read an analysis name as %s (it reads yes, no, on, off, true and false without quotes "
                            "as true or false); write the name in double quotes, e.g. name: \"yes\"." % _abc2_show(name))
    if isinstance(name, (int, float)):
        raise WorkflowError("Config key ancombc2: YAML read an analysis name as the number %s (it reads 12:30 as 750 and 010 as 8, for example); "
                            "write the name in double quotes, e.g. name: \"run1\"." % _abc2_show(name))
    if isinstance(name, _abc2_dt.date):
        raise WorkflowError("Config key ancombc2: YAML read an analysis name as the date %s; write it in double quotes, e.g. name: \"%s\"." % (name, name.isoformat()[:10]))
    if not isinstance(name, str) or not _abc2_re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", name):
        raise WorkflowError("Config key ancombc2: analysis name %s may only contain the letters A-Z and a-z, digits, '_', '.' and '-', and must "
                            "start with a letter, a digit or '_' (it becomes part of file names)." % _abc2_show(name))
    if name in seen:
        raise WorkflowError("Config key ancombc2: the analysis name '%s' is used twice." % name)
    w = "Config key ancombc2 (analysis '%s'): " % name
    for k in a:
        if k != "name" and k not in ANCOMBC2_DEFAULTS:
            hint = ANCOMBC2_HINTS.get(k)
            _abc2_fail(w, "unknown setting '%s'%s. The settings are: name, %s." % (k, " (%s)" % hint if hint else "", ", ".join(ANCOMBC2_DEFAULTS)))
    s = {k: (dict(v) if isinstance(v, dict) else list(v) if isinstance(v, list) else v) for k, v in ANCOMBC2_DEFAULTS.items()}
    s.update({k: v for k, v in a.items() if k != "name"})
    s["name"] = name
    s["fix_formula"] = _abc2_formula(w, "fix_formula", s["fix_formula"], "age + smoking + condition")
    if not s["fix_formula"]:
        _abc2_fail(w, "fix_formula is required: the fixed effects, e.g. fix_formula: \"age + smoking + condition\".")
    s["rand_formula"] = _abc2_formula(w, "rand_formula", s["rand_formula"] if s["rand_formula"] is not None else "", "(1 | subject_ID)")
    if not isinstance(s["group"], str):
        _abc2_fail(w, "group must be one mapping-file column name (or \"\"), not %s." % _abc2_show(s["group"]))
    if not isinstance(s["levels"], list) or any(isinstance(x, (list, dict)) or x is None for x in s["levels"]):
        _abc2_fail(w, "levels must be a list of the group's values, reference first, e.g. levels: [A, B, C], not %s." % _abc2_show(s["levels"]))
    if any(isinstance(x, bool) for x in s["levels"]):
        _abc2_fail(w, "levels %s: YAML reads yes, no, true, false, on and off without quotes as true or false; quote the values, e.g. levels: [\"no\", \"yes\"]." % _abc2_show(s["levels"]))
    s["levels"] = [str(x) for x in s["levels"]]
    if len(set(s["levels"])) != len(s["levels"]):
        _abc2_fail(w, "levels lists a value twice: %s." % _abc2_show(s["levels"]))
    if s["levels"] and not s["group"]:
        _abc2_fail(w, "levels needs group: they are the values of the group column.")
    if not isinstance(s["tax_level"], str) or s["tax_level"].lower() not in ABC2_TAX_LEVELS:
        _abc2_fail(w, "tax_level must be one of %s, not %s." % (", ".join(ABC2_TAX_LEVELS), _abc2_show(s["tax_level"])))
    s["tax_level"] = s["tax_level"].lower()
    if s["p_adj_method"] not in ABC2_P_ADJ:
        _abc2_fail(w, "p_adj_method must be one of %s, not %s." % (", ".join(ABC2_P_ADJ), _abc2_show(s["p_adj_method"])))
    _abc2_num(w, "alpha", s["alpha"], 0, 1, lo_open=True)
    _abc2_num(w, "prv_cut", s["prv_cut"], 0, 1)
    _abc2_num(w, "lib_cut", s["lib_cut"], 0)
    _abc2_num(w, "s0_perc", s["s0_perc"], 0, 1)
    _abc2_num(w, "pseudo", s["pseudo"], 0)
    _abc2_num(w, "n_cl", s["n_cl"], 1, whole=True)
    _abc2_num(w, "null_permutations", s["null_permutations"], 0, whole=True)
    for k in ("pseudo_sens", "conservative", "struc_zero", "neg_lb", "global", "pairwise", "dunnet", "trend", "verbose", "compare_conservative"):
        _abc2_bool(w, k, s[k])
    s["iter_control"] = _abc2_block(w, "iter_control", a.get("iter_control"), ANCOMBC2_DEFAULTS["iter_control"])
    s["em_control"] = _abc2_block(w, "em_control", a.get("em_control"), ANCOMBC2_DEFAULTS["em_control"])
    s["mdfdr_control"] = _abc2_block(w, "mdfdr_control", a.get("mdfdr_control"), ANCOMBC2_DEFAULTS["mdfdr_control"])
    s["trend_control"] = _abc2_block(w, "trend_control", a.get("trend_control"), ANCOMBC2_DEFAULTS["trend_control"])
    s["lme_control"] = _abc2_lme_control(w, a.get("lme_control"))
    _abc2_num(w, "iter_control: tol", s["iter_control"]["tol"], 0, lo_open=True)
    _abc2_num(w, "iter_control: max_iter", s["iter_control"]["max_iter"], 1, whole=True)
    _abc2_bool(w, "iter_control: verbose", s["iter_control"]["verbose"])
    _abc2_num(w, "em_control: tol", s["em_control"]["tol"], 0, lo_open=True)
    _abc2_num(w, "em_control: max_iter", s["em_control"]["max_iter"], 1, whole=True)
    if s["mdfdr_control"]["fwer_ctrl_method"] not in ABC2_P_ADJ:
        _abc2_fail(w, "mdfdr_control: fwer_ctrl_method must be one of %s, not %s." % (", ".join(ABC2_P_ADJ), _abc2_show(s["mdfdr_control"]["fwer_ctrl_method"])))
    _abc2_num(w, "mdfdr_control: B", s["mdfdr_control"]["B"], 1, whole=True)
    _abc2_num(w, "trend_control: B", s["trend_control"]["B"], 1, whole=True)
    cs = s["trend_control"]["contrasts"] or {}
    if not isinstance(cs, dict):
        _abc2_fail(w, "trend_control: contrasts must be named patterns, e.g. contrasts: {up: increasing, peak_at_B: {umbrella: B}}, not %s." % _abc2_show(cs))
    for cn, c in cs.items():
        if not isinstance(cn, str):
            _abc2_fail(w, "trend_control: YAML read the contrast name %s as %s; write it in double quotes, e.g. \"up\": increasing." % (_abc2_show(cn), _abc2_kind(cn)))
        if c in ("increasing", "decreasing"):
            continue
        if isinstance(c, dict) and set(c) == {"umbrella"} and isinstance(c["umbrella"], bool):
            _abc2_fail(w, "trend_control: contrast '%s' peaks at %s: YAML reads yes, no, true, false, on and off without quotes as true or false; quote the level, e.g. {umbrella: \"yes\"}." % (cn, _abc2_show(c["umbrella"])))
        # a level as levels has it: YAML reads 2024-12-15 as a date, which str() writes back as the mapping file has it
        if isinstance(c, dict) and set(c) == {"umbrella"} and isinstance(c["umbrella"], (str, int, float, _abc2_dt.date)) and not isinstance(c["umbrella"], bool):
            if str(c["umbrella"]) not in s["levels"]:
                _abc2_fail(w, "trend_control: contrast '%s' peaks at '%s', which is not in levels (%s)." % (cn, c["umbrella"], ", ".join(s["levels"])))
            continue
        rows = c.get("rows") if isinstance(c, dict) else None
        node = c.get("node") if isinstance(c, dict) else None
        if not (isinstance(c, dict) and set(c) == {"rows", "node"} and isinstance(rows, list) and rows and
                all(isinstance(r, list) and len(r) == len(rows) and all(_abc2_finite(x) for x in r) for r in rows) and
                isinstance(node, int) and not isinstance(node, bool) and 1 <= node <= len(rows)):
            _abc2_fail(w, "trend_control: contrast '%s' must be increasing, decreasing, {umbrella: <level>} or {rows: [[...], ...], node: <n>} "
                          "with a square matrix (one row and one column per level after the reference) and node between 1 and the number of rows; it is %s." % (cn, _abc2_show(c)))
        if s["levels"] and len(rows) != len(s["levels"]) - 1:
            _abc2_fail(w, "trend_control: contrast '%s' has %d rows, but levels lists %d values, so it needs %d." % (cn, len(rows), len(s["levels"]), len(s["levels"]) - 1))
    tests = [k for k in ("global", "pairwise", "dunnet", "trend") if s[k]]
    if not s["group"]:
        need = tests + [k for k in ("struc_zero", "neg_lb") if s[k]]
        if need:
            _abc2_fail(w, "%s need%s group: the categorical column whose levels are compared." % (", ".join(need), "s" if len(need) == 1 else ""))
    if s["neg_lb"] and not s["struc_zero"]:
        _abc2_fail(w, "neg_lb is a rule of the structural-zero detection; it needs struc_zero: true.")
    if s["trend"]:
        if not s["levels"]:
            _abc2_fail(w, "trend needs levels: the order of the group's levels that the pattern follows, reference first, e.g. levels: [low, mid, high].")
        if not cs:
            _abc2_fail(w, "trend needs at least one pattern under trend_control: contrasts, e.g. contrasts: {up: increasing, down: decreasing}.")
    if s["compare_conservative"] and not s["pseudo_sens"]:
        _abc2_fail(w, "compare_conservative compares the sensitivity analysis run both ways; it needs pseudo_sens: true.")
    if not isinstance(s["null_variable"], str):
        _abc2_fail(w, "null_variable must be one mapping-file column name (or \"\" for the group), not %s." % _abc2_show(s["null_variable"]))
    if s["null_permutations"] > 0 and not (s["null_variable"] or s["group"]):
        _abc2_fail(w, "null_permutations needs group or null_variable: the column whose values the check permutes.")
    return s

if not isinstance(config.get("ancombc2") or [], list):
    raise WorkflowError("Config key ancombc2 must be a list of analyses (or [] for none), e.g.\n  ancombc2:\n    - name: main\n      fix_formula: \"age + condition\"\n      group: condition")
ANCOMBC2 = {}
for _abc2_a in (config.get("ancombc2") or []):
    _abc2_s = _ancombc2_analysis(_abc2_a, ANCOMBC2)
    ANCOMBC2[_abc2_s["name"]] = _abc2_s
# The settings as the jobs get them. n_cl is left out: it travels as the job's threads, so a change of cores reruns
# nothing (ancombc2() gives identical results for any n_cl under a fixed seed, as it uses doRNG). The fit (and so the
# tables and plots made from it) and the conservative comparison do not get the checks' settings, and the null check
# gets only its own two, so changing null_permutations or null_variable reruns only the null check, and
# compare_conservative only adds or removes the comparison's job.
ABC2_CHECK_KEYS = ("null_permutations", "null_variable", "compare_conservative")
ANCOMBC2_FIT_JSON = {k: _abc2_json.dumps({kk: vv for kk, vv in v.items() if kk != "n_cl" and kk not in ABC2_CHECK_KEYS}, sort_keys=True, default=str) for k, v in ANCOMBC2.items()}
ANCOMBC2_NULL_JSON = {k: _abc2_json.dumps({kk: vv for kk, vv in v.items() if kk not in ("n_cl", "compare_conservative")}, sort_keys=True, default=str) for k, v in ANCOMBC2.items()}
ANCOMBC2_SAMPLES = config["mysample"] if isinstance(config["mysample"], list) else [config["mysample"]]

def _ancombc2_subjects(w):
    return subjects_as_text(w.sample, formulas=[ANCOMBC2[w.analysis]["rand_formula"]])   # mapping_file.py

def _ancombc2_tax(w):
    return "data/ancombc2/%s/taxonomy.tsv" % w.sample if ANCOMBC2[w.analysis]["tax_level"] != "feature" else ""

ANCOMBC2_TESTS = {"global": "res_global", "pairwise": "res_pair", "dunnet": "res_dunn", "trend": "res_trend"}

def _ancombc2_outputs(sample, name):
    s = ANCOMBC2[name]
    base = "data/ancombc2/%s/%s–" % (sample, name)
    plots = "data/plots/ancombc2_%s/%s–" % (sample, name)
    out = [base + x for x in ("summary.txt", "res.tsv", "samp_frac.tsv", "delta.tsv", "feature_table.tsv", "bias_correct_log_table.tsv", "not_tested.tsv")]
    out += [plots + "waterfall.svg", plots + "heatmap–res.svg"]
    for flag, comp in ANCOMBC2_TESTS.items():
        if s[flag]:
            out += [base + comp + ".tsv", plots + "heatmap–" + comp + ".svg"]
    if s["struc_zero"]:
        out.append(base + "zero_ind.tsv")
    if s["pseudo_sens"]:
        out.append(base + "ss_tab.tsv")
    if s["null_permutations"] > 0:
        out += [base + "null.tsv", plots + "null.svg"]
    if s["compare_conservative"]:
        out.append(base + "conservative.tsv")
    return out

rule ancombc2_taxonomy: # the taxonomy of each feature from the biom file's observation metadata (only for analyses with a tax_level)
   conda:
      "../../workflow/envs/biom.yaml"
   wildcard_constraints:
      sample="[^/]+"
   input:
      "data/{sample}.biom"
   output:
      "data/ancombc2/{sample}/taxonomy.tsv"
   log:
      "data/logs/ancombc2–{sample}–taxonomy.txt"
   message: "ANCOM-BC2: reading the taxonomy of {wildcards.sample} from its biom file"
   shell:
      "python ./workflow/scripts/ancombc2_taxonomy.py {input:q} {output:q} > {log:q} 2>&1"

rule ancombc2_fit: # one ancombc2() fit: the primary analysis and every table each fit has
   conda:
      "../../workflow/envs/ancombc2.yaml"
   wildcard_constraints:
      sample="[^/]+",
      analysis="[^/–]+"
   input:
      tsv="data/tsv/{sample}.tsv",
      map="data/{sample}.txt",
      tax=lambda w: _ancombc2_tax(w) or []
   output:
      rds="data/ancombc2/{sample}/{analysis}–fit.rds",
      summary=report("data/ancombc2/{sample}/{analysis}–summary.txt", caption="../report/ancombc2.rst", category="ANCOM-BC2", subcategory="{analysis}",
                     labels={"Description": "Settings, samples, names and notes of the fit", "Data type": "Text file", "Analysis": "{analysis}"}),
      res=report("data/ancombc2/{sample}/{analysis}–res.tsv", caption="../report/ancombc2.rst", category="ANCOM-BC2", subcategory="{analysis}",
                 labels={"Description": "Primary analysis (res): log fold change, SE, W, p, q and diff of every coefficient", "Data type": "Table", "Analysis": "{analysis}"}),
      samp_frac="data/ancombc2/{sample}/{analysis}–samp_frac.tsv",
      delta="data/ancombc2/{sample}/{analysis}–delta.tsv",
      feature_table="data/ancombc2/{sample}/{analysis}–feature_table.tsv",
      bias_correct="data/ancombc2/{sample}/{analysis}–bias_correct_log_table.tsv",
      not_tested=report("data/ancombc2/{sample}/{analysis}–not_tested.tsv", caption="../report/ancombc2.rst", category="ANCOM-BC2", subcategory="{analysis}",
                        labels={"Description": "Taxa and coefficients not tested or set to NA, with the reason", "Data type": "Table", "Analysis": "{analysis}"})
   params:
      settings=lambda w: ANCOMBC2_FIT_JSON[w.analysis],
      tax=_ancombc2_tax,
      prefix="data/ancombc2/{sample}/{analysis}",
      reference_levels=lambda w: reference_arg([ANCOMBC2[w.analysis]["group"]], [ANCOMBC2[w.analysis]["fix_formula"], ANCOMBC2[w.analysis]["rand_formula"]]),   # reference_levels.py
      subjects=_ancombc2_subjects
   threads: lambda w: ANCOMBC2[w.analysis]["n_cl"]
   resources:
      mem_mb=get_mem_mb
   log:
      "data/logs/ancombc2–{sample}–{analysis}.txt"
   message: "ANCOM-BC2: fitting analysis {wildcards.analysis} on {wildcards.sample}"
   shell:
      "Rscript --vanilla ./workflow/scripts/ancombc2_fit.R -i {input.tsv:q} -m {input.map:q} --taxonomy={params.tax:q} "
      "--settings={params.settings:q} --threads={threads} --prefix={params.prefix:q} --reference_levels={params.reference_levels:q} > {log:q} 2>&1"

rule ancombc2_plots: # the vignette's waterfall plot and the heatmap of the primary analysis
   conda:
      "../../workflow/envs/ancombc2.yaml"
   wildcard_constraints:
      sample="[^/]+",
      analysis="[^/–]+"
   input:
      "data/ancombc2/{sample}/{analysis}–fit.rds"
   output:
      waterfall=report("data/plots/ancombc2_{sample}/{analysis}–waterfall.svg", caption="../report/ancombc2.rst", category="ANCOM-BC2", subcategory="{analysis}",
                       labels={"Description": "Waterfall plot: significant log fold changes of each coefficient", "Data type": "Plot - SVG", "Analysis": "{analysis}"}),
      heatmap=report("data/plots/ancombc2_{sample}/{analysis}–heatmap–res.svg", caption="../report/ancombc2.rst", category="ANCOM-BC2", subcategory="{analysis}",
                     labels={"Description": "Heatmap of the primary analysis", "Data type": "Plot - SVG", "Analysis": "{analysis}"})
   params:
      width=config["width"][0],
      height=config["height"][0]
   log:
      "data/logs/ancombc2–{sample}–{analysis}–plots.txt"
   message: "ANCOM-BC2: plotting analysis {wildcards.analysis} of {wildcards.sample}"
   shell:
      "Rscript --vanilla ./workflow/scripts/ancombc2_output.R -i {input:q} --plots --waterfall={output.waterfall:q} --heatmap={output.heatmap:q} "
      "-x {params.width} -y {params.height} > {log:q} 2>&1"

rule ancombc2_test: # the global, pairwise, Dunnett-type or trend test: its table and heatmap
   conda:
      "../../workflow/envs/ancombc2.yaml"
   wildcard_constraints:
      sample="[^/]+",
      analysis="[^/–]+",
      component="res_global|res_pair|res_dunn|res_trend"
   input:
      "data/ancombc2/{sample}/{analysis}–fit.rds"
   output:
      tsv=report("data/ancombc2/{sample}/{analysis}–{component}.tsv", caption="../report/ancombc2.rst", category="ANCOM-BC2", subcategory="{analysis}",
                 labels={"Description": "{component}", "Data type": "Table", "Analysis": "{analysis}"}),
      svg=report("data/plots/ancombc2_{sample}/{analysis}–heatmap–{component}.svg", caption="../report/ancombc2.rst", category="ANCOM-BC2", subcategory="{analysis}",
                 labels={"Description": "Heatmap of {component}", "Data type": "Plot - SVG", "Analysis": "{analysis}"})
   params:
      width=config["width"][0],
      height=config["height"][0]
   log:
      "data/logs/ancombc2–{sample}–{analysis}–{component}.txt"
   message: "ANCOM-BC2: {wildcards.component} of analysis {wildcards.analysis} on {wildcards.sample}"
   shell:
      "Rscript --vanilla ./workflow/scripts/ancombc2_output.R -i {input:q} --component={wildcards.component} --table={output.tsv:q} --heatmap={output.svg:q} "
      "-x {params.width} -y {params.height} > {log:q} 2>&1"

rule ancombc2_table: # structural zeros (zero_ind) or sensitivity scores (ss_tab)
   conda:
      "../../workflow/envs/ancombc2.yaml"
   wildcard_constraints:
      sample="[^/]+",
      analysis="[^/–]+",
      component="zero_ind|ss_tab"
   input:
      "data/ancombc2/{sample}/{analysis}–fit.rds"
   output:
      report("data/ancombc2/{sample}/{analysis}–{component}.tsv", caption="../report/ancombc2.rst", category="ANCOM-BC2", subcategory="{analysis}",
             labels={"Description": "{component}", "Data type": "Table", "Analysis": "{analysis}"})
   log:
      "data/logs/ancombc2–{sample}–{analysis}–{component}.txt"
   message: "ANCOM-BC2: {wildcards.component} of analysis {wildcards.analysis} on {wildcards.sample}"
   shell:
      "Rscript --vanilla ./workflow/scripts/ancombc2_output.R -i {input:q} --component={wildcards.component} --table={output:q} > {log:q} 2>&1"

rule ancombc2_null: # label-permutation null check: refits with the group (or null_variable) permuted; p-value shares and histogram
   conda:
      "../../workflow/envs/ancombc2.yaml"
   wildcard_constraints:
      sample="[^/]+",
      analysis="[^/–]+"
   input:
      tsv="data/tsv/{sample}.tsv",
      map="data/{sample}.txt",
      tax=lambda w: _ancombc2_tax(w) or []
   output:
      tsv=report("data/ancombc2/{sample}/{analysis}–null.tsv", caption="../report/ancombc2.rst", category="ANCOM-BC2", subcategory="{analysis}",
                 labels={"Description": "Null check: rejection rates with permuted labels", "Data type": "Table", "Analysis": "{analysis}"}),
      svg=report("data/plots/ancombc2_{sample}/{analysis}–null.svg", caption="../report/ancombc2.rst", category="ANCOM-BC2", subcategory="{analysis}",
                 labels={"Description": "Null check: p-value histograms with permuted labels", "Data type": "Plot - SVG", "Analysis": "{analysis}"})
   params:
      settings=lambda w: ANCOMBC2_NULL_JSON[w.analysis],
      tax=_ancombc2_tax,
      width=config["width"][0],
      height=config["height"][0],
      reference_levels=lambda w: reference_arg([ANCOMBC2[w.analysis]["group"]], [ANCOMBC2[w.analysis]["fix_formula"], ANCOMBC2[w.analysis]["rand_formula"]]),   # reference_levels.py
      subjects=_ancombc2_subjects
   threads: lambda w: ANCOMBC2[w.analysis]["n_cl"]
   resources:
      mem_mb=get_mem_mb
   log:
      "data/logs/ancombc2–{sample}–{analysis}–null.txt"
   message: "ANCOM-BC2: null check of analysis {wildcards.analysis} on {wildcards.sample}"
   shell:
      "Rscript --vanilla ./workflow/scripts/ancombc2_check.R --null -i {input.tsv:q} -m {input.map:q} --taxonomy={params.tax:q} "
      "--settings={params.settings:q} --threads={threads} --table={output.tsv:q} --plot={output.svg:q} -x {params.width} -y {params.height} --reference_levels={params.reference_levels:q} > {log:q} 2>&1"

rule ancombc2_conservative: # the sensitivity analysis run with conservative flipped, and the two compared
   conda:
      "../../workflow/envs/ancombc2.yaml"
   wildcard_constraints:
      sample="[^/]+",
      analysis="[^/–]+"
   input:
      tsv="data/tsv/{sample}.tsv",
      map="data/{sample}.txt",
      tax=lambda w: _ancombc2_tax(w) or []
   output:
      report("data/ancombc2/{sample}/{analysis}–conservative.tsv", caption="../report/ancombc2.rst", category="ANCOM-BC2", subcategory="{analysis}",
             labels={"Description": "Sensitivity analysis with conservative TRUE and FALSE", "Data type": "Table", "Analysis": "{analysis}"})
   params:
      settings=lambda w: ANCOMBC2_FIT_JSON[w.analysis],
      tax=_ancombc2_tax,
      reference_levels=lambda w: reference_arg([ANCOMBC2[w.analysis]["group"]], [ANCOMBC2[w.analysis]["fix_formula"], ANCOMBC2[w.analysis]["rand_formula"]]),   # reference_levels.py
      subjects=_ancombc2_subjects
   threads: lambda w: ANCOMBC2[w.analysis]["n_cl"]
   resources:
      mem_mb=get_mem_mb
   log:
      "data/logs/ancombc2–{sample}–{analysis}–conservative.txt"
   message: "ANCOM-BC2: conservative TRUE vs FALSE for analysis {wildcards.analysis} on {wildcards.sample}"
   shell:
      "Rscript --vanilla ./workflow/scripts/ancombc2_check.R --conservative -i {input.tsv:q} -m {input.map:q} --taxonomy={params.tax:q} "
      "--settings={params.settings:q} --threads={threads} --table={output:q} --reference_levels={params.reference_levels:q} > {log:q} 2>&1"

rule ancombc2:
   input:
      [f for _abc2_n in ANCOMBC2 for _abc2_smp in ANCOMBC2_SAMPLES for f in _ancombc2_outputs(_abc2_smp, _abc2_n)]

# ---- 2. abc2 in DAtest -----------------------------------------------------------------------------------------------
ABC2_DEFAULTS = {
    "covariates": "", "p_adj_method": "BH", "alpha": 0.05, "prv_cut": 0, "lib_cut": 0, "s0_perc": 0.05, "pseudo": 0,
    "pseudo_sens": True, "conservative": True, "struc_zero": False, "neg_lb": False,
    "iter_control": {"tol": 0.01, "max_iter": 20, "verbose": False},
    "em_control": {"tol": 0.00001, "max_iter": 100},
    "lme_control": {},
}
ABC2_ONLY_MODULE = {
    "fix_formula": "abc2 always tests the column DAtest compares (config key group); adjust for other columns with covariates",
    "rand_formula": "in paired_diff abc2 adds the subject (config key subjectID) as a random intercept itself; other random effects are in the ancombc2 module",
    "group": "abc2 tests the column DAtest compares, set by config key group",
    "levels": "DAtest compares two levels at a time", "tax_level": "DAtest spikes and tests features; taxonomic levels are in the ancombc2 module",
    "global": "DAtest compares two levels at a time; the multi-group tests are in the ancombc2 module",
    "pairwise": "DAtest compares two levels at a time; the multi-group tests are in the ancombc2 module",
    "dunnet": "DAtest compares two levels at a time; the multi-group tests are in the ancombc2 module",
    "trend": "DAtest compares two levels at a time; the multi-group tests are in the ancombc2 module",
    "mdfdr_control": "DAtest compares two levels at a time; the multi-group tests are in the ancombc2 module",
    "trend_control": "DAtest compares two levels at a time; the multi-group tests are in the ancombc2 module",
    "n_cl": "DAtest runs added methods in one process with cores = 1; the ancombc2 module has n_cl",
    "verbose": "abc2 writes ANCOM-BC2's warnings to the diff logs; its progress messages are in the ancombc2 module",
    "null_permutations": "DAtest's spike-in runs are abc2's checks; the null check is in the ancombc2 module",
    "compare_conservative": "list abc2 and abc2r in DA_tests to compare the sensitivity filter on and off",
}

def _abc2_settings(block):
    w = "Config key abc2: "
    if block is None:
        block = {}
    if not isinstance(block, dict):
        raise WorkflowError("Config key abc2 must be a block of abc2's settings (leave it out for the defaults), e.g.\n  abc2:\n    covariates: \"age + smoking\"\n    p_adj_method: holm")
    for k in block:
        if k not in ABC2_DEFAULTS:
            hint = ABC2_ONLY_MODULE.get(k)
            _abc2_fail(w, "%s is not available in DAtest (%s)." % (k, hint) if hint else
                       "unknown setting '%s'. The settings are: %s." % (k, ", ".join(ABC2_DEFAULTS)))
    s = {k: (dict(v) if isinstance(v, dict) else v) for k, v in ABC2_DEFAULTS.items()}
    s.update(block)
    s["covariates"] = _abc2_formula(w, "covariates", s["covariates"] if s["covariates"] is not None else "", "age + smoking")
    if s["p_adj_method"] not in ABC2_P_ADJ:
        _abc2_fail(w, "p_adj_method must be one of %s, not %s." % (", ".join(ABC2_P_ADJ), _abc2_show(s["p_adj_method"])))
    _abc2_num(w, "alpha", s["alpha"], 0, 1, lo_open=True)
    _abc2_num(w, "prv_cut", s["prv_cut"], 0, 1)
    _abc2_num(w, "lib_cut", s["lib_cut"], 0)
    _abc2_num(w, "s0_perc", s["s0_perc"], 0, 1)
    _abc2_num(w, "pseudo", s["pseudo"], 0)
    for k in ("pseudo_sens", "conservative", "struc_zero", "neg_lb"):
        _abc2_bool(w, k, s[k])
    if s["neg_lb"] and not s["struc_zero"]:
        _abc2_fail(w, "neg_lb is a rule of the structural-zero detection; it needs struc_zero: true.")
    s["iter_control"] = _abc2_block(w, "iter_control", block.get("iter_control"), ABC2_DEFAULTS["iter_control"])
    s["em_control"] = _abc2_block(w, "em_control", block.get("em_control"), ABC2_DEFAULTS["em_control"])
    s["lme_control"] = _abc2_lme_control(w, block.get("lme_control"))
    _abc2_num(w, "iter_control: tol", s["iter_control"]["tol"], 0, lo_open=True)
    _abc2_num(w, "iter_control: max_iter", s["iter_control"]["max_iter"], 1, whole=True)
    _abc2_bool(w, "iter_control: verbose", s["iter_control"]["verbose"])
    _abc2_num(w, "em_control: tol", s["em_control"]["tol"], 0, lo_open=True)
    _abc2_num(w, "em_control: max_iter", s["em_control"]["max_iter"], 1, whole=True)
    lists = [k for k in ("DA_tests", "paired_DA_tests") if "abc2r" in (config.get(k) or [])]
    if lists and not s["pseudo_sens"]:
        _abc2_fail(w, "%s list%s abc2r, which is abc2 with p set to 1 for taxa that fail the sensitivity analysis, so it needs pseudo_sens: true." % (" and ".join(lists), "s" if len(lists) == 1 else ""))
    return s

ABC2 = _abc2_settings(config.get("abc2"))
ABC2_JSON = _abc2_json.dumps(ABC2, sort_keys=True, default=str)

ruleorder: testDA_done_abc2 > testDA_done
ruleorder: testDA_abc2 > testDA
ruleorder: EffSizePowerTest_abc2 > EffSizePowerTest
ruleorder: testDApair_abc2 > testDApair
ruleorder: EffSizePowerTestPaired_abc2 > EffSizePowerTestPaired

def ids_testDA_abc2(wildcards):
    # The comparisons of abc2 and abc2r in diff. testDA_abc2 reads makeBiomForEffectSize's copy of them (make_tsv.smk),
    # as testDApair reads makeBiomForEffectSizePaired's, not makeBiomForDAtest's: that copy follows abc2's covariates.
    d = checkpoints.makeBiomForEffectSize.get(sample=wildcards.sample, group=wildcards.group, minabund=wildcards.minabund, minread=wildcards.minread, minsample=wildcards.minsample).output[0]
    return expand("data/diff/{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}/diff–{pairwiseCats}–{theTest}.tsv", sample=wildcards.sample, group=wildcards.group, theTest=wildcards.theTest, minabund=wildcards.minabund, minread=wildcards.minread, minsample=wildcards.minsample, pairwiseCats=glob_wildcards(_abc2_os.path.join(d, "{pairwiseCats}.tsv")).pairwiseCats)

rule testDA_done_abc2: # rule testDA_done (DAtest.smk) for abc2 and abc2r
   wildcard_constraints:
      theTest="abc2r?"
   input:
      ids_testDA_abc2
   output:
      temporary(touch("tmp/testDA_{sample}–{group}–{theTest}–minAbd{minabund}minR{minread}minS{minsample}–done.txt"))

# The full mapping file (--abc2_mapping, for the covariates) is not an input of these four rules: every edit of the file would
# run abc2 again. They have its samples, groups and covariates as a param instead (_split_key(): make_tsv.smk), because a value
# in a sample outside the comparison counts too: it can make a covariate text for all samples.
rule testDA_abc2: # rule testDA (DAtest.smk) for abc2 and abc2r: their settings, the full mapping file (covariates), makeBiomForEffectSize's copies
   conda:
      "../../workflow/envs/DAtest.yaml"
   wildcard_constraints:
      theTest="abc2r?"
   input:
      tsv="data/tmp/diff/EffectSize–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}–{theTest}/{pairwiseCats}.tsv",
      map="data/tmp/diff/EffectSize–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}–{theTest}/{pairwiseCats}.txt"
   output:
      testfile=report("data/diff/{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}/diff–{pairwiseCats}–{theTest}.tsv",
      caption="../report/DAtest_subject_test.rst",
      category="Differential abundance – {sample} – {group} – {pairwiseCats}",
      labels={
              "Description": "{theTest} – Differential abundance for samples",
              "Data type": "Text file"})
   params:
      abc2=ABC2_JSON,
      mapping=lambda w: _split_key(w, [w.theTest]),
      reference_levels=lambda w: reference_arg([w.group])   # reference_levels.py
   log:
      "data/logs/testDA–{sample}–{group}–{pairwiseCats}–{theTest}–minAbd{minabund}minR{minread}minS{minsample}.txt"
   message: "Differential abundance: Test {wildcards.theTest} for {wildcards.sample} – {wildcards.pairwiseCats}."
   shell:
      '''
      Rscript --vanilla workflow/scripts/DA_test.R -i {input.tsv:q} -m {input.map:q} -c {wildcards.group} -s {wildcards.minsample} -r {wildcards.minread} -a {wildcards.minabund} -o {output.testfile:q} -t {wildcards.theTest} --abc2={params.abc2:q} --abc2_mapping=data/{wildcards.sample:q}.txt --reference_levels={params.reference_levels:q} --reference_map=data/{wildcards.sample}.txt > {log:q} 2>&1
      '''

rule EffSizePowerTest_abc2: # rule EffSizePowerTest (DAtest.smk) for abc2 and abc2r
   conda:
      "../../workflow/envs/DAtest.yaml"
   wildcard_constraints:
      theTest="abc2r?"
   input:
      tsv="data/tmp/diff/EffectSize–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}–{theTest}/{pairwiseCats}.tsv",
      map="data/tmp/diff/EffectSize–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}–{theTest}/{pairwiseCats}.txt"
   output:
      thefile="data/diff/{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}/AUC_FDR_Power/effectSize–{effectSize}–{theTest}/{pairwiseCats}.tsv"
   params:
      abc2=ABC2_JSON,
      mapping=lambda w: _split_key(w, [w.theTest])
   log:
      "data/logs/EffectSize–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}–effectSize–{effectSize}–{theTest}–{pairwiseCats}.log"
   message: "Effect size power testing for {wildcards.sample} – {wildcards.pairwiseCats} – test {wildcards.theTest} – Effect size {wildcards.effectSize}"
   shell:
      '''
      Rscript --vanilla workflow/scripts/DA_effectsize.R -i {input.tsv:q} -t {wildcards.theTest} -e {wildcards.effectSize} -m {input.map:q} -c {wildcards.group} -s {wildcards.minsample} -r {wildcards.minread} -a {wildcards.minabund} -p data/tmp/ --abc2={params.abc2:q} --abc2_mapping=data/{wildcards.sample:q}.txt -o {output:q} > {log:q} 2>&1
      '''

rule testDApair_abc2: # rule testDApair (DAtest_pair.smk) for abc2 and abc2r
   conda:
      "../../workflow/envs/DAtest.yaml"
   wildcard_constraints:
      theTest="abc2r?"
   input:
      tsv="data/tmp/diffPaired/EffectSize–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}–{theTest}/{pairwiseCats}.tsv",
      map="data/tmp/diffPaired/EffectSize–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}–{theTest}/{pairwiseCats}.txt"
   output:
      testfile=report("data/diffpaired/{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}/diffPaired–{pairwiseCats}–{theTest}.tsv",
      caption="../report/DAtest_subject_test.rst",
      category="Differential abundance – Patient-level analysis – {sample} – {group} – {pairwiseCats}",
      labels={
              "Description": "{theTest} – Differential abundance for paired samples",
              "Data type": "Text file"})
   params:
      subjectID=PAIRED_SUBJECT,
      abc2=ABC2_JSON,
      mapping=lambda w: _split_key(w, [w.theTest]),
      reference_levels=lambda w: reference_arg([w.group])   # reference_levels.py
   log:
      "data/logs/testDAPair–{sample}–{group}–{pairwiseCats}–{theTest}–minAbd{minabund}minR{minread}minS{minsample}.txt"
   message: "Differential abundance Paired: Test {wildcards.theTest} for {wildcards.sample} – {wildcards.pairwiseCats}"
   shell:
      '''
      Rscript --vanilla workflow/scripts/DApair_test.R -i {input.tsv:q} -m {input.map:q} -c {wildcards.group} -s {wildcards.minsample} -r {wildcards.minread} -a {wildcards.minabund} -o {output.testfile:q} -t {wildcards.theTest} -u {params.subjectID} --abc2={params.abc2:q} --abc2_mapping=data/{wildcards.sample:q}.txt --reference_levels={params.reference_levels:q} --reference_map=data/{wildcards.sample}.txt > {log:q} 2>&1
      '''

rule EffSizePowerTestPaired_abc2: # rule EffSizePowerTestPaired (DAtest_pair.smk) for abc2 and abc2r
   conda:
      "../../workflow/envs/DAtest.yaml"
   wildcard_constraints:
      theTest="abc2r?"
   input:
      tsv="data/tmp/diffPaired/EffectSize–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}–{theTest}/{pairwiseCats}.tsv",
      map="data/tmp/diffPaired/EffectSize–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}–{theTest}/{pairwiseCats}.txt"
   output:
      thefile="data/diffpaired/{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}/AUC_FDR_Power/effectSize–{effectSize}–{theTest}/{pairwiseCats}.tsv"
   params:
      subjectID=PAIRED_SUBJECT,
      runs=PAIRED_DA_RUNS,
      abc2=ABC2_JSON,
      mapping=lambda w: _split_key(w, [w.theTest])
   log:
      "data/logs/EffectSizePair–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}–effectSize–{effectSize}–{theTest}–{pairwiseCats}.log"
   message: "Effect size power testing for {wildcards.sample} – {wildcards.pairwiseCats} – test {wildcards.theTest} – Effect size {wildcards.effectSize}"
   shell:
      '''
      Rscript --vanilla workflow/scripts/DApair_effectsize.R -i {input.tsv:q} -t {wildcards.theTest} -e {wildcards.effectSize} -m {input.map:q} -c {wildcards.group} -s {wildcards.minsample} -r {wildcards.minread} -a {wildcards.minabund} -u {params.subjectID} -p data/tmp/ --runs {params.runs} --abc2={params.abc2:q} --abc2_mapping=data/{wildcards.sample:q}.txt -o {output:q} > {log:q} 2>&1
      '''
