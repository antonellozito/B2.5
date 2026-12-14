"""Entry point of the Python graphics of b2plot, b2run (b2pl, b2yg ...
b2yr) and carre2 (carre.exe), run as
python $SOLPSTOP/modules/B2.5/src/b2plot/py OPTIONS

-h lists the options. All b2plot values are computed by the Fortran b2plot
(b2pl.exe).

Any Python 3 syntax up to the requirements check, so that an old
interpreter still prints the requirements message.
"""

import os
import sys

if not __package__:
    # run as a directory or file: load this directory as the package
    # b2plot, and not its modules as top-level modules
    import importlib.util
    _here = os.path.dirname(os.path.realpath(__file__))
    sys.path = [p for p in sys.path
                if os.path.realpath(p or ".") != _here]
    _spec = importlib.util.spec_from_file_location(
        "b2plot", os.path.join(_here, "__init__.py"),
        submodule_search_locations=[_here])
    sys.modules["b2plot"] = importlib.util.module_from_spec(_spec)
    _spec.loader.exec_module(sys.modules["b2plot"])



def main(argv=None):
    from b2plot import command  # the requirements check comes first
    args = command.prepare(argv)
    if isinstance(args, int):
        return args
    return command.run(args)

if __name__ == "__main__":
    sys.exit(main())
