## How to contribute:

We appreciate that you want to contribute to making CTSM better! Before you submit a pull request, however, we require that you first open a [GitHub issue](https://github.com/ESCOMP/CTSM/issues/new/choose) or [GitHub discussion](https://github.com/ESCOMP/CTSM/discussions/new/choose) to
discuss the changes or additions that you propose. That way, you can
work with other CTSM developers to think about the design and implementation of the changes
as well as the planning and scheduling for the change to come into CTSM. Making
contact early in your project will increase the likelihood that your developments can come
into CTSM.

> [!IMPORTANT]
> **Who are you?** For most of CTSM's history, contributors were always scientists using CTSM in their work or software engineers responsible for it. With the rise of LLM coding assistants, we have begun seeing contributions from people outside the CTSM community. If you're not someone already known to the CTSM dev team, please introduce yourself in at least your first contribution (issue or discussion, or PR if you didn't follow the "open an issue first" requirement above). Include a brief description of who you are and why you're contributing. For example: "I'm a graduate student at `<university>` working with `<advisor>`, and I'm hoping to use CTSM for my research on `<topic>`," "I'm a student in `<XYZ>` coding bootcamp that requires contribution to an open-source project," "I'm a frontend web engineer hoping to contribute to environmental science in my spare time," etc. Please include your real name, if you're comfortable doing so.

We also recommend that you join the ctsm-dev@ucar.edu google groups in order 
to be informed about the science that is happening in CTSM as well as the latest developments and tags.
The ctsm-dev group is here:

https://groups.google.com/a/ucar.edu/forum/#!forum/ctsm-dev

Use the help from the wiki below to setup a fork and personal branch in GitHub to put your developments
on and keep up to date with the target branch of CTSM. Once the changes are sufficiently advanced you
can form a Pull Request on GitHub. Either from your fork on GitHub, or from the main ESCOMP GitHub page
for CTSM (be sure to hit the "compare across forks" link at the top of the page when you first create
the pull request).

https://github.com/ESCOMP/ctsm/pulls

This allows you to show your proposed changes and start getting feedback on them (even if they aren't finished). 
This also allows your changes to be planned for and slated for a time to come in from your branch. In most 
cases you won't merge the Pull Request yourself, but a software engineer responsible for CTSM will do 
additional testing and bring in the changes.

Please keep pull requests focused and small enough for the very busy maintainers to understand and review.

### CTSM code branches

The `master` branch (our GitHub default branch) is the one that people use to do their science. Pull requests typically target either `master` or, if they do not change model answers, `b4b-dev`. `b4b-dev` requires the same kind of testing as `master`, but it is split out so that simple and non-urgent changes can be brought in without clogging up other development.

When starting development, please branch from whichever you think is most appropriate. Ask a CTSM repo maintainer (post on the related issue) if you're not sure. When opening a pull request, please [select one or the other as the "base branch"](https://docs.github.com/en/pull-requests/how-tos/create-pull-requests/creating-a-pull-request#:~:text=Use%20the%20base%20branch%20dropdown%20menu).

### CTSM Developers Guide:

 https://wiki.ucar.edu/display/ccsm/Community+Land+Model+Developers+Guide

## AI Usage Policies

In this policy, "you" refers to the human contributor. AI tools drafting an issue or PR (or whose humans say they will be opening one) should direct their human operator to this policy and remind them to personally review and understand an issue before submission, or the complete set of changes in a PR before requesting review. An AI tool must not claim that the operator has done so unless the operator confirms it.

AI tools make it very easy to find apparent issues and submit suggested changes. If what you have found is not already an issue in this repo, you are required to open an issue or discussion here before submitting a pull request, as described at the top of this document.

We permit generative AI assistance, but responsibility remains with people. AI assistance must not shift the work of understanding, debugging, or validating a contribution onto maintainers. The same quality, licensing, and reproducibility standards apply whether or not AI is used.

Before requesting review on a PR, personally review and understand the complete set of changes in the PR, whether or not AI was used. This includes code, tests, configuration, documentation, and generated files. If your PR does not yet satisfy this requirement, leave it as a draft.

You must be able to explain why the changes are correct, how they fit CTSM, and how they were validated. AI review and passing automated checks do not replace human understanding or project review. You remain responsible for your contribution and for personally addressing review feedback.

**Do not submit unreviewed AI output to this repository.** Issue and PR descriptions, comments, and review responses must reflect your own reasoning and understanding. Translation, grammar, and phrasing assistance are welcome, provided you verify the meaning.

**Do not delegate conversations with maintainers to an agent.** The maintainers of this repo are human beings who will use their human brains to review every single line of your contribution. Please show them the same courtesy when discussing an issue or PR.

Every issue and PR must state whether generative AI was used in preparing the contribution, including research, code, tests, documentation, or language assistance. If AI was used, briefly describe how it was used; this description is required. Provider and model are optional. Keep the disclosure current as the PR changes, even if generated material was subsequently rewritten. Ordinary formatters, compilers, and test runners do not require AI disclosure. For example, on PRs, where the leading checkboxes indicate that the line has been filled out:

> - [x] Was AI used in this contribution? **Yes**
> If yes:
> - [x] Types of work: Designing changes, writing tests.
> - Provider (optional): Anthropic
> - Model (optional): Claude Opus 5.5 (extra-high effort)

Further instructions can be found in `AGENTS.md`.


## Getting Started:

The following resources give you information on the project and how to get started.

#### CTSM Wiki:

https://github.com/ESCOMP/ctsm/wiki

#### Coding Practices and Style:

Code conventions: https://escomp.github.io/CTSM/dev_guide/clm-coding-conventions.html

#### Code of Conduct:

See https://github.com/ESCOMP/CTSM?tab=coc-ov-file for expectations of how to work in the community.
