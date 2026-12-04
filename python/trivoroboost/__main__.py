import sys

from ._core import cli


def main():
    try:
        cli(sys.argv[1:])
    except ValueError as error:
        sys.exit(f"error: {error}")


if __name__ == "__main__":
    main()
