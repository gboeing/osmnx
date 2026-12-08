# Contributing guidelines

Thanks for using OSMnx and for considering contributing to it by opening an issue or pull request. Every piece of software is a work in progress. This project is the result of many hours of work contributed freely its contributors and the many people that build the projects on which it depends. Thank you for contributing!

## I have a "how-to" or usage question!

Please ask your question on [StackOverflow](https://stackoverflow.com/search?q=osmnx), as we reserve the issue tracker for bug reports and new feature development. Any such questions asked in the issue tracker will be automatically closed.

## I have an installation problem!

Ensure you have followed the installation instructions in the [documentation](https://osmnx.readthedocs.io/). If you installed OSMnx via conda-forge, please open an issue at its [feedstock](https://github.com/conda-forge/osmnx-feedstock/issues).

## I have a feature proposal!

The OSMnx project follows three principles when considering new functionality:

- It is useful for a broad set of users.
- It generalizes well.
- It is not trivially easy for users to implement themselves.

Post your proposal on the [issue tracker](https://github.com/gboeing/osmnx/issues), and _provide all the information requested in the template_, so we can review it together (some proposals may not be a good fit for the project).

## I found a bug!

- Read the error message, then review the [documentation](https://osmnx.readthedocs.io/) and OSMnx [Examples Gallery](https://github.com/gboeing/osmnx-examples), which cover key concepts, installation, and package usage.
- Search through the open and closed [issues](https://github.com/gboeing/osmnx/issues) to see if the problem has already been reported.
- If the problem is with a dependency of OSMnx, open an issue in that dependency's repo.
- If the problem is with OSMnx itself, please open an issue in the [issue tracker](https://github.com/gboeing/osmnx/issues), and _provide all the information requested in the template_, including a minimal standalone example so others can independently and completely reproduce the bug.

## How do I create a minimal standalone reproducible example?

We need a minimal standalone example code snippet to be able to reproduce and in turn troubleshoot your problem (also provide the resulting complete error traceback if your code generates an error). This code snippet must be:

_Minimal_: the absolute fewest lines of code necessary to reproduce your problem without any extraneous code or data unrelated to your specific problem. This usually requires reworking your code and data down to just a few lines necessary to generate the error.

_Standalone_: all imports, data, and variables must be completely defined within the snippet itself so others can independently run it from top to bottom by copying/pasting it into a Python interpreter. Do not link to or load external files and do not provide screenshots of code or error messages: provide all code, data, and tracebacks inline as text.

## How do I open a pull request?

Do not open a pull request without first opening an issue and discussing your proposal there first. Once we have agreed on a plan of action, you can open a pull request to resolve it:

- Fork the repo, make your change, update the [changelog](./CHANGELOG.md), run the [tests](./tests), and submit a pull request.
- Adhere to the project's code and docstring standards by running its [pre-commit](.pre-commit-config.yaml) hooks.
- Respond to code review.

## AI-assisted contributions

This project has been conceived, developed, and maintained by humans for years. We plan to keep it that way. AI-written code routinely introduces over-engineered complexity, technical debt, and a lack of understanding. Writing code is cheap. Judicious maintenance, wise decision-making, and sustaining an open-source project are hard. For these reasons, issues or PRs substantially written by AI (or appearing to be so) will be automatically closed. By contributing to this project, we ask you -- the human -- to act as a member of our community. If that commitment isn't right for you, other projects are probably a better fit for your interests.
