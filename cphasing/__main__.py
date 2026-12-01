#!/usr/bin/env python
# -*- coding:utf-8 -*-


from contextlib import nullcontext
import sys

from ._numeric_threads import single_threaded_numeric_libraries


def main(*, check_allhic=False):
    # The root Click options are flags. Apply the limit before cli imports NumPy.
    commands = [arg for arg in sys.argv[1:] if not arg.startswith("-")][:2]
    limited = commands[:1] in (["pipeline"], ["pipe"]) or commands in (
        ["collapse", "from-gfa"], ["collapsed", "from-gfa"],
    )
    budget = single_threaded_numeric_libraries() if limited else nullcontext()
    with budget:
        from .cli import cli
        if check_allhic:
            from .utilities import check_allhic_version
            check_allhic_version()
        return cli()


if __name__ == "__main__":
    main()
