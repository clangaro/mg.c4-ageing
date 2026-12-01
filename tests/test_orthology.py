"""MGI orthology mapping on a small fixture report (no network)."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from orthology import map_human_to_mouse  # noqa: E402

FIXTURE = os.path.join(os.path.dirname(__file__), "fixtures", "hom_mouse_human_small.rpt")


def test_map_human_to_mouse():
    mapping, dropped = map_human_to_mouse(["CST7", "CES1", "HLA-A", "NOTAGENE"], path=FIXTURE)
    assert mapping == {"CST7": "Cst7"}
    assert dict(dropped) == {
        "CES1": "one-to-many",
        "HLA-A": "many-to-many",
        "NOTAGENE": "not found",
    }


if __name__ == "__main__":
    test_map_human_to_mouse()
    print("ok")
