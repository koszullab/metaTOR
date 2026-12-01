"""Plain text of what rich-click prints."""

import re

# CSI sequences (colours, bold...) and OSC sequences (hyperlinks).
_ANSI = re.compile(r"\x1b(?:\[[0-?]*[ -/]*[@-~]|\][^\x07\x1b]*(?:\x07|\x1b\\))")


def plain(text):
    """``text`` without its ANSI escape codes."""
    return _ANSI.sub("", text)


def squeezed(text):
    """``text`` without whitespace, nor the frame that rich draws around an
    error: what a message says, however rich wrapped it. Rich wraps an error at
    its spaces, but a path too long for a line (macOS's temporary directories)
    at one of its hyphens, which joining the lines with spaces cannot undo."""
    return re.sub(r"[\s│]+", "", text)
