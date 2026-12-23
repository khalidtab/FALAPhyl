# The shape of config values, for every rule file. Included first by workflow/snakefile, which turns the single values of
# the older list keys into lists right after it.
#   config_list(value)                              a list as it is; [] for None; a single value as a one-item list
#   config_flag(value, where, default=False)        true or false, also when the config has it as text
#   config_block(value, where, known, hints=None)   a copy of a block of settings, or a stop when it holds an unknown key
# `where` starts the message, e.g. "Config key netcomi", or "Config key beta_models: model 'x'" for an entry of a list.
import difflib


def config_list(value):
    """A list as it is, [] for None (a key without a value), and a single value as a one-item list."""
    if value is None:
        return []
    return value if isinstance(value, list) else [value]


def config_flag(value, where, default=False):
    """True or False. The words true, false, yes, no, on and off count as text too, in any case: --config passes the
    values inside a block as text, and "false" in quotes would otherwise switch a module on. `default` when nothing is given."""
    if value is None or isinstance(value, (bool, str)):
        word = "" if value is None else str(value).strip().lower()
        if word == "":
            return default
        if word in ("true", "yes", "on"):
            return True
        if word in ("false", "no", "off"):
            return False
    raise WorkflowError("%s must be true or false, got %s." % (where, _config_shown(value)))


def config_block(value, where, known, hints=None):
    """The block as a new dict, {} for None. A key that is not in `known` stops the run: it would otherwise be ignored, and
    the analysis would run with the default. The message proposes the nearest known key, or the one `hints` gives for a
    name that another block uses, e.g. hints={"random_effect": "random"}."""
    if value is None:
        return {}
    if not isinstance(value, dict):
        raise WorkflowError("%s must be a block of settings (%s), got %s." % (where, ", ".join(known), _config_shown(value)))
    hints, unknown = hints or {}, []
    for key in value:
        if key not in known:
            near = [hints[key]] if key in hints else difflib.get_close_matches(str(key).lower(), known, 1)
            unknown.append("'%s'%s" % (key, " (did you mean '%s'?)" % near[0] if near else ""))
    if unknown:
        raise WorkflowError("%s: unknown setting%s %s. The settings are: %s."
                            % (where, "s" if len(unknown) > 1 else "", ", ".join(unknown), ", ".join(known)))
    return dict(value)


def _config_shown(value):
    """A value of the wrong shape, for a message."""
    if isinstance(value, (list, dict)):
        return "a list" if isinstance(value, list) else "a block"
    return "'%s'" % (str(value).lower() if isinstance(value, bool) else value)
