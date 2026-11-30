"""Write-scope hook for a vacua-filter campaign (Claude Code PreToolUse hook).

During a campaign (environment variable VF_CAMPAIGN=1) the agent may write exactly two places:
    vacua_filter/strategy.py        and        vacua_filter/certificates/**
plus the system temporary directory. Any other Write / Edit / NotebookEdit is blocked (exit 2,
reason on stderr). Outside a campaign the hook allows everything, so normal work is unaffected.

It reads the hook JSON on stdin ({"tool_name": ..., "tool_input": {"file_path": ...}}).
Fail-closed during a campaign: unreadable input or a missing path is a block.

LIMIT, stated: this covers the file-editing tools only. A shell command can still write anywhere;
the backstop for that is tools/check_frozen.py, run at the start of every iteration.

Installation is the owner's step (see tools/hook_settings_snippet.json); it was not installed by
the session that wrote it.
"""
import json
import os
import pathlib
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[2]
ALLOWED_FILE = ROOT / "vacua_filter" / "strategy.py"
ALLOWED_DIR = ROOT / "vacua_filter" / "certificates"
EDIT_TOOLS = {"Write", "Edit", "NotebookEdit", "MultiEdit"}


def decide(payload, campaign):
    """Return (allow: bool, reason: str)."""
    if not campaign:
        return True, "no campaign running"
    try:
        tool = payload["tool_name"]
        if tool not in EDIT_TOOLS:
            return True, "not a file-editing tool"
        raw = payload["tool_input"].get("file_path") or payload["tool_input"].get("notebook_path")
        if not raw:
            return False, "no file path in the tool input"
        p = pathlib.Path(os.path.realpath(raw if os.path.isabs(raw) else ROOT / raw))
    except Exception as e:                                   # malformed input: block
        return False, f"unreadable hook input ({type(e).__name__})"
    tmp = pathlib.Path(os.path.realpath(tempfile.gettempdir()))
    if p == ALLOWED_FILE or ALLOWED_DIR in p.parents or tmp in p.parents:
        return True, "inside the write scope"
    return False, f"{p} is outside the campaign write scope (strategy.py, certificates/)"


if __name__ == "__main__":
    campaign = os.environ.get("VF_CAMPAIGN") == "1"
    try:
        payload = json.load(sys.stdin)
    except Exception:
        payload = None
    allow, reason = decide(payload, campaign) if payload is not None else ((not campaign), "unreadable hook input")
    if not allow:
        print("vacua filter: blocked -- " + reason, file=sys.stderr)
        sys.exit(2)
    sys.exit(0)
