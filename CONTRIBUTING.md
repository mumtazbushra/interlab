# Contributing

Corrections and suggestions are welcome.

- **Found a mistake in a formula or a number?** Open an issue and say what you expected, what you got, and the input that shows it. A small CSV that reproduces the problem helps most.
- **Want to change the code?** Open a pull request. Add or update a test in `tests/test_interlab.py` for the behaviour you change, and run `python -m unittest discover -s tests` before you submit.
- **Please do not attach real laboratory data** that you are not free to publish. Use `python -m interlab synth` to make an example instead.

The package has no dependencies outside the Python standard library. Please keep it that way, so it can be installed in a laboratory without extra software.
