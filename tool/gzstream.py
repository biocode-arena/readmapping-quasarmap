#!/usr/bin/env python3
import gzip
import shutil
import sys


def main() -> None:
    with gzip.open(sys.argv[1], "rb") as src:
        shutil.copyfileobj(src, sys.stdout.buffer, length=1024 * 1024)


if __name__ == "__main__":
    main()
