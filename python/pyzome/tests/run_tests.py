"""Run pyzome unit tests without pytest: python -m pyzome.tests.run_tests
(also pytest-compatible: test_*.py files use plain asserts)."""
import importlib
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.dirname(__file__))


def main():
    total = 0
    t0 = time.time()
    for name in ("test_geometry", "test_topology", "test_serialize",
                 "test_directions"):
        mod = importlib.import_module(name)
        for attr in sorted(dir(mod)):
            if attr.startswith("test_"):
                getattr(mod, attr)()
                total += 1
                print(f"ok {name}.{attr}")
    print(f"{total} tests passed in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
