# NetCoMi association networks for every level of each `group` column, and netCompare between each pair of levels.
# Off unless config "netcomi" has enabled: true; with the block absent or disabled the target "netcomi" resolves to nothing.
import csv
import itertools
import os
import shlex

NETCOMI = {"enabled": False, "method": "spieceasi", "compare": True, "permutations": 0, "top_features": 50, "min_samples": 10}
NETCOMI.update(config.get("netcomi") or {})
if NETCOMI["method"] not in ("spieceasi", "sparcc", "spring", "pearson"):
    raise WorkflowError("Config key netcomi: method is '%s'; use spieceasi, sparcc, spring or pearson." % NETCOMI["method"])
for _key, _least in (("top_features", 2), ("min_samples", 3)):
    if isinstance(NETCOMI[_key], bool) or not isinstance(NETCOMI[_key], int) or NETCOMI[_key] < _least:
        raise WorkflowError("Config key netcomi: %s must be a whole number of at least %d." % (_key, _least))
_netcomi_perms = NETCOMI["permutations"]   # NetCoMi cannot run a single permutation
if isinstance(_netcomi_perms, bool) or not isinstance(_netcomi_perms, int) or _netcomi_perms < 0 or _netcomi_perms == 1:
    raise WorkflowError("Config key netcomi: permutations must be 0 (no permutation tests) or a whole number of at least 2.")
# Subject column (config key subjectID): pairs the permutation tests when two levels are matched 1:1 on it.
# Passed as a ready "-u <column>" option, or nothing: Snakemake's {x:q} renders an empty value as nothing, not ''.
_netcomi_subject = config.get("subjectID") or [""]
_netcomi_subject = str((_netcomi_subject if isinstance(_netcomi_subject, list) else [_netcomi_subject])[0] or "")
NETCOMI_SUBJECT = "-u " + shlex.quote(_netcomi_subject) if _netcomi_subject else ""

def netcomi_levels(sample, group):
    """Sorted values of mapping column `group` ("" and NA are missing), read as text like netcomi.R reads them."""
    path = "data/%s.txt" % sample
    if not os.path.exists(path):
        raise WorkflowError("NetCoMi lists the levels of '%s' from the mapping file %s, which does not exist." % (group, path))
    with open(path, newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    if group not in rows[0]:
        raise WorkflowError("Column '%s' is not in the mapping file %s (config key group)." % (group, path))
    i = rows[0].index(group)
    levels = sorted({r[i] for r in rows[1:] if len(r) > i and r[i] not in ("", "NA")})
    for level in levels:
        if "/" in level or "–" in level or "_vs_" in level:
            raise WorkflowError("NetCoMi: value '%s' of column '%s' is used in file names and must not contain '/', an en dash or '_vs_'." % (level, group))
    return levels

def netcomi_targets(wildcards):
    if not NETCOMI["enabled"]:
        return []
    files = []
    for s in config["mysample"]:
        for g in config["group"]:
            levels = netcomi_levels(s, g)
            files += ["data/network_netcomi/%s/%s–%s–edges.tsv" % (s, g, l) for l in levels]
            if NETCOMI["compare"]:
                for a, b in itertools.combinations(levels, 2):
                    files += ["data/network_netcomi/%s/%s–%s_vs_%s–netCompare.txt" % (s, g, a, b),
                              "data/plots/netcomi_%s/%s–%s_vs_%s.svg" % (s, g, a, b)]
    return files

rule netcomi_network: # The network of one level: nodes are the top_features most abundant features (shared by all levels of the column)
   conda:
      "../../workflow/envs/netcomi.yaml"
   wildcard_constraints:
      group="[^/–]+",
      level="[^/–]+"
   input:
      tsv="data/tsv/{sample}.tsv",
      map="data/{sample}.txt"
   output:
      "data/network_netcomi/{sample}/{group}–{level}–edges.tsv"
   params:
      method=NETCOMI["method"],
      top=NETCOMI["top_features"],
      min_samples=NETCOMI["min_samples"],
      subject=NETCOMI_SUBJECT
   resources:
      mem_mb=get_mem_mb
   log:
      "data/logs/netcomi–{sample}–{group}–{level}.txt"
   message: "NetCoMi: {params.method} network of {wildcards.group} = {wildcards.level} in {wildcards.sample}"
   shell:
      "Rscript --vanilla ./workflow/scripts/netcomi.R -i {input.tsv} -m {input.map} -g {wildcards.group:q} -a {wildcards.level:q} -t {params.method} -n {params.top} -k {params.min_samples} {params.subject} -e {output:q} > {log:q} 2>&1"

rule netcomi_compare: # netCompare of two levels: global measures, Jaccard index of centralities and putative hubs, adjusted Rand index; plot of both networks
   conda:
      "../../workflow/envs/netcomi.yaml"
   wildcard_constraints:
      group="[^/–]+",
      levelA="[^/–]+",
      levelB="[^/–]+"
   input:
      tsv="data/tsv/{sample}.tsv",
      map="data/{sample}.txt"
   output:
      txt="data/network_netcomi/{sample}/{group}–{levelA}_vs_{levelB}–netCompare.txt",
      svg="data/plots/netcomi_{sample}/{group}–{levelA}_vs_{levelB}.svg"
   params:
      method=NETCOMI["method"],
      top=NETCOMI["top_features"],
      min_samples=NETCOMI["min_samples"],
      subject=NETCOMI_SUBJECT,
      perms=NETCOMI["permutations"],
      width=config["width"][0],
      height=config["height"][0]
   threads: 4 if NETCOMI["permutations"] > 0 else 1   # the permutation tests run in parallel
   resources:
      mem_mb=get_mem_mb
   log:
      "data/logs/netcomi–{sample}–{group}–{levelA}_vs_{levelB}.txt"
   message: "NetCoMi: comparing the {params.method} networks of {wildcards.group} = {wildcards.levelA} and {wildcards.levelB} in {wildcards.sample}; permutation tests: {params.perms} (0 = none; each permutation re-estimates both networks, see the README's NetCoMi section for run times)"
   shell:
      "Rscript --vanilla ./workflow/scripts/netcomi.R -i {input.tsv} -m {input.map} -g {wildcards.group:q} -a {wildcards.levelA:q} -b {wildcards.levelB:q} -t {params.method} -n {params.top} -k {params.min_samples} {params.subject} -p {params.perms} -c {threads} -o {output.txt:q} -s {output.svg:q} -x {params.width} -y {params.height} > {log:q} 2>&1"

rule netcomi:
   input:
      netcomi_targets
