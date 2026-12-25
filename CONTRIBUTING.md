<!-- omit in toc -->

# Contributing to CLAuDE (CLimate Analysis using Digital Estimations)

First off, thanks for taking the time to contribute! ❤️

All types of contributions are encouraged and valued. See the [Table of Contents](#table-of-contents) for different ways to help and details about how this project handles them. Please make sure to read the relevant section before making your contribution. It will make it a lot easier for us maintainers and smooth out the experience for all involved. The community looks forward to your contributions. 🎉

> And if you like the project, but just don't have time to contribute, that's fine. There are other easy ways to support the project and show your appreciation, which we would also be very happy about:
>
> - Star the project
> - Tweet about it
> - Refer this project in your project's readme

## Table of Contents

- [I Have a Question](#i-have-a-question)
- [I Want To Contribute](#i-want-to-contribute)
  - [Reporting Bugs](#reporting-bugs)
  - [Suggesting Enhancements](#suggesting-enhancements)
  - [Your First Code Contribution](#your-first-code-contribution)
  - [Improving The Documentation](#improving-the-documentation)
- [Styleguides](#style-guides)
  - [Commit Messages](#commit-messages)
  - [Code style](#code-style)
  - [Other Requirements for Submission](#other-requirements-for-submission)

## I Have a Question

> If you want to ask a question, we assume that you have read the available [Documentation](docs/README.md).

Before you ask a question, it is best to search for existing [Issues](https://github.com/Planet-Factory/claude/issues) that might help you. In case you have found a suitable issue and still need clarification, you can write your question in this issue. It is also advisable to search the internet for answers first.

If you then still feel the need to ask a question and need clarification, we recommend the following:

- Open an [Issue](https://github.com/Planet-Factory/claude/issues/new).
- Provide as much context as you can about what you're running into.
- Provide project and platform versions (python, os, etc.), depending on what seems relevant.

We will then take care of the issue as soon as possible.

## I Want To Contribute!

> ### Legal Notice
>
> When contributing to this project, you must agree that you have authored 100% of the content, that you have the necessary rights to the content and that the content you contribute may be provided under the project license.

### Reporting Bugs

#### Before Submitting a Bug Report

A good bug report shouldn't leave others needing to chase you up for more information. Therefore, we ask you to investigate carefully, collect information and describe the issue in detail in your report. Please complete the following steps in advance to help us fix any potential bug as fast as possible.

- Make sure that you are using the latest version.
- Determine if your bug is really a bug and not an error on your side e.g. using incompatible environment components/versions (Make sure that you have read the [documentation](docs/README.md). If you are looking for support, you might want to check [this section](#i-have-a-question), or check out the planet factory [discord channel](https://discord.com/channels/412010011825405972/724548486799949884)).
- To see if other users have experienced (and potentially already solved) the same issue you are having, check if there is not already a bug report existing for your bug or error in the [bug tracker](https://github.com/Planet-Factory/claude/issues?q=label%3Abug).
- Also make sure to search the internet (including Stack Overflow) to see if users outside the GitHub community have discussed the issue.
- Collect information about the bug:
  - Stack trace (traceback)
  - OS, Platform and Version (Windows, GNU-Linux, macOS, x86, ARM)
  - Version of the Python Interpreter you are using
  - Possibly your input and the output
  - Can you reliably reproduce the issue? And can you also reproduce it with older versions?

#### How Do I Submit a Good Bug Report?

> You must never report security related issues, vulnerabilities or bugs including sensitive information to the issue tracker, or elsewhere in public. Instead, sensitive bugs must be sent by email to <planetfactory@simonoxphys.com>.

We use GitHub issues to track bugs and errors. If you run into an issue with the project:

- Open an [Issue](https://github.com/Planet-Factory/claude/issues/new). (Since we can't be sure at this point whether it is a bug or not, we ask you not to talk about a bug yet and not to label the issue.)
- Explain the behavior you would expect and the actual behavior.
- Please provide as much context as possible and describe the _reproduction steps_ that someone else can follow to recreate the issue on their own. This usually includes your code. For good bug reports you should isolate the problem and create a reduced test case.
- Provide the information you collected in the previous section.

Once it's filed:

- The project team will label the issue accordingly.
- A team member will try to reproduce the issue with your provided steps. If there are no reproduction steps or no obvious way to reproduce the issue, the team will ask you for those steps and mark the issue as `needs-repro`. Bugs with the `needs-repro` tag will not be addressed until they are reproduced.
- If the team is able to reproduce the issue, it will be marked `needs-fix`, as well as possibly other tags (such as `critical`), and the issue will be left to be [implemented by someone](#your-first-code-contribution).

### Suggesting Enhancements

This section guides you through submitting an enhancement suggestion for CLAuDE

#### Before Submitting an Enhancement

- Make sure that you are using the latest version.
- Read the [documentation](docs/README.md) carefully and find out if the functionality is already covered, maybe by an individual configuration.
- Perform a [search](https://github.com/Planet-Factory/claude/issues) to see if the enhancement has already been suggested. If it has, add a comment to the existing issue instead of opening a new one.
- Find out whether your idea fits with the scope and aims of the project. It's up to you to make a strong case to convince the project's developers of the merits of this feature. Keep in mind that we want features that will be useful to the majority of our users and not just a small subset. If you're just targeting a minority of users, consider writing an add-on/plugin library.

#### How Do I Submit a Good Enhancement Suggestion?

Enhancement suggestions are tracked as [GitHub issues](https://github.com/Planet-Factory/claude/issues).

- Use a **clear and descriptive title** for the issue to identify the suggestion.
- Provide a **step-by-step description of the suggested enhancement** in as many details as possible.
- **Describe the current behavior** and **explain which behavior you expected to see instead** and why. At this point you can also tell which alternatives do not work for you.
- You may want to **include screenshots and animated GIFs** which help you demonstrate the steps or point out the part which the suggestion is related to. You can use [this tool](https://www.cockos.com/licecap/) to record GIFs on macOS and Windows, and [this tool](https://github.com/colinkeenan/silentcast) or [this tool](https://gitlab.gnome.org/Archive/byzanz) on Linux (NOTE: the Wayland display server makes screen-recording more difficult due to security policies, so you may have to find another tool).
- **Explain why this enhancement would be useful** to most CLAuDE users. You may also want to point out the other projects that solved it better and which could serve as inspiration.

## Your First Code Contribution

### Getting Started

Make sure that you have the latest stable version of [python](https://www.python.org/downloads/) installed.

Create a fork of the GitHub repository ([see here](https://docs.github.com/en/pull-requests/collaborating-with-pull-requests/working-with-forks/about-forks)), and clone the forked repository to your local machine, or use a GitHub Codespace.

Now create a virtual environment, and activate it by running:

<details><summary>Windows</summary>
<p>

`PS> python -m venv venv`

`PS> venv\Scripts\activate`

`(venv) PS> `

</p></details>

<details><summary>macOS/Linux</summary>
<p>

`$ python3 -m venv venv`

`$ source venv/bin/activate`

`(venv) $ `

</p>
</details>

<br />

Now install the required dependencies by running the command:

<details><summary>Windows</summary>
<p>

`(venv) PS> python -m pip install -r model/requirements.txt`

</p></details>

<details><summary>macOS/Linux</summary>
<p>

`(venv) $ python3 -m pip install -r model/requirements.txt`

</p>
</details>

### Creating a Pull Request

To begin the process of merging your changes into the existing codebase, you will need to create a [Pull Request](https://docs.github.com/en/pull-requests/collaborating-with-pull-requests/proposing-changes-to-your-work-with-pull-requests/about-pull-requests). This allows discussion and validation of your changes to occur, and potentially add follow-up commits.

You can create a Pull Request either through GitHub.com or through the GitHub [CLI](https://cli.github.com). If this PR is linked to any issues, and might close that issue when merged, then make sure to link those Issues in the body of your Pull Request. Please follow the structure laid out in the [Pull Request Template](.github/PULL_REQUEST_TEMPLATE.md) when creating a Pull Request to ensure that all the required information is there for review.

### Improving The Documentation

The [documentation index](docs/README.md) lists every document and what it is for.

If you add, move or rename a file, run `python .github/check_docs.py` from the top of the repository. It finds links and file paths in the documents that lead nowhere, and GitHub runs it on every push and pull request.

## Style guides

### Commit Messages

Commit messages should be succinct and to the point. Additional details can be added in the description of the Pull Request.

### Code Style

We want this repository to be readable by any possible users, and therefore we enforce the [PEP8](https://peps.python.org/pep-0008/) guide across all Python files. Please consider running [psf/black](https://pypi.org/project/black/), [autopep8](https://pypi.org/project/autopep8/) or [flake8](https://pypi.org/project/flake8/), before committing code, to fix any outstanding issues. Many IDEs will have extensions that will report style violations, so consider using one.

In addition to PEP8 styling, please note the following guidelines:

- Please write using Python 3.11+. For instance: `print()` is a function in Python 3, and so `print "Hello World!` will not work, but `print("Hello World!")` will.
- Please focus hard on the naming of functions, classes and variables. This codebase is used by a wide variety of people, some of who might not come from a Physics or Computer Science background. Therefore, ensure that:

  - Single letter variable names are avoided. Sure, the equation you're implementing may use a symbol to represent a variable, but it is recommended to write the full name in code.
  - You expand acronyms. Again, this allows code to be more efficiently read, preventing the searching up of some arbitrary acronym.
  - You provide a citation and link to a paper anytime you use an equation (or set of equations), other than fundamental laws of thermodynamics or a primitive equation. Citations should follow the conventions laid out [here](https://numpydoc.readthedocs.io/en/latest/format.html#references), and included in the docstring of the relevant function.
  - You follow the [Python Naming Conventions](https://pep8.org/#prescriptive-naming-conventions). `variable_names` and `function_names` should be `lower_case`, `CONSTANTS` in `UPPERCASE`, `ClassNames` should be `CamelCase`, etc.

- We encourage the use of formatted string literals and Python [f-strings](https://realpython.com/python-f-strings/#f-strings-a-new-and-improved-way-to-format-strings-in-python) where they make the code easier to read.

- The use of [Python Type Hints](https://docs.python.org/3/library/typing.html) is encouraged for function parameters and return values. [mypy](http://mypy-lang.org/) will be run on any code committed to the repository, so make sure that you run it locally before contributing.

  ```py
  def sum_ab(a: int, b: int) -> int:
      return a + b
  ```

  Instructions on how to install mypy can be found [here](https://github.com/python/mypy). Please use the command `mypy --ignore-missing-imports --check-untyped-defs .` to test all files, or `mypy --ignore-missing-imports --check-untyped-defs path/to/file.py` to test a specific file.

- Docstrings should be used when introducing a new function or class. If you used a Wikipedia Article, and academic journal, or some other source, a persistent URL to that source should be added to the docstring. Trivial comments should not be used, only provide a comment when you think that more clarification might be needed for someone who doesn't understand the concept as well.

- [List comprehensions and generators](https://docs.python.org/3/tutorial/datastructures.html#list-comprehensions) are preferred over the use of `lambda`, `map`, `filter` and `reduce`, but the most important thing is to write code that is easy to read, and easy to maintain.

- If you require a third-party module, that is not already in the `requirements.txt`, please do not add it to that file, as it is automatically generated on push. Additionally, please state the justification for the use of the library in your Pull Request.

### Other Requirements for Submission

- Strictly use `snake_case` for your `file_names`.
- Please avoid creating new directories if at all possible. Try to fit your work into the existing directory structure. If you believe that a new directory is important for what you want to achieve, then please add additional detail to your Pull Request regarding this.
- If you have modified/added code, make sure that the all code runs correctly, not just your feature/fix.
- If you have modified/added documentation, ensure that your language is concise, and contains no grammatical or spelling errors.
- If your change affects what the documentation says, update it too. See [Improving The Documentation](#improving-the-documentation).

## Attribution

This guide is based on the **contributing-gen**. [Make your own](https://github.com/bttger/contributing-gen)!

All additions henrygrv, June 2023
