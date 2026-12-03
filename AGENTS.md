# AGENTS.md

**Read and obey all standards described in `CONTRIBUTING.md`, including the webpage linked under "Coding Practices and Style," which you can also find in this repo at `doc/source/dev_guide/clm-coding-conventions.md`.**

## General rules
- You must assume that any development design or implementation plan documents will not be brought into the repository upon merge. It's fine to commit them and even open pull requests with them present, but the maintainers will require that you remove them before merge. Therefore, all work you do -- code comments, persistent documentation, commit messages -- must eventually stand on its own without reference to those documents.

## Commits

Commits must, as much as possible, do one "thing" and do it completely. It's fine for commits to work in multiple places across the codebase, if this is necessary to perform one coherent step of development.

### Commit messages

Commit messages are summaries, not documentation. **Cap the body at 200 words** (headline and trailers don't count). If it takes more, the extra belongs somewhere else. These rules bind every commit, whoever or whatever makes it.

Cover: what changed and why; deliberate divergences from a reference implementation or an upstream convention; anything a future bisect would need. State verification status honestly — including "not compiled, built, or run" when that is the case (for documentation or config-only commits, state e.g. whether `doc/build_docs` was run or that the change is documentation-only and not compiled, built, or run). Verification status is not development history.

- **The "headlines" of commit messages must be written in plain language** as much as possible, such that they can be understood by someone familiar with CTSM but not necessarily with the issue being addressed.
- **Never restate what a code comment already says.** Before writing a paragraph explaining a mechanism, check whether the explanation lives at the site. If it does, omit the mechanism from the commit message while keeping what changed, the high-level why, and the other items above (note that a non-obvious why probably belongs in a code comment too). If an explanation belongs in a code comment or elsewhere rather than the commit log, don't compensate in the log.
- **No derivations, algebra, or worked arithmetic.** A message that shows its work is a comment in the wrong file.
- **No unsourced numbers.** Figures in a message are permanent and read as established. If a number rests on an assumption with no citation, leave it out or say plainly that it is provisional and where it's tracked.
- **No development history.** A commit message describes the commit, not how it came to be. Not "second review round", not what an earlier version of the change did, not which commits got squashed into this one. Not where the change came from (a review, a finding, a round; the exceptions are numeric or URL references to GitHub issues, PRs, or discussions such as `#1234` or `Fixes #1234`, and references to development plan documents as covered in the next bullet), not a comparison with another commit, and no hash of a commit on the same unmerged branch. Test: would the sentence still be true and useful to someone reading this commit alone, a year from now? The log outlives every artifact that would explain such a sentence: plan files etc. are deleted at the merge, review threads are not in `git log`, and commits on an unmerged branch can be amended or rebased, leaving a hash of a sibling commit pointing at nothing. A sentence about a process step that has not happened yet ("the run is pending") is false from the moment it happens.
- **No part of any commit message may reference development plan documents without at least explaining the referent.** E.g., "Task 2 Step 4" is not acceptable without saying what that *is* (e.g., "Separate xyz functionality into a separate subroutine"). Ideally, though, such references would be stripped by rewriting history (see "Rewriting history" below) before requesting review on a PR, and as mentioned above the maintainers will at least require that you remove them before merge. That effort might be worth it to you and/or your human in the service of better tracking your work, but know that it will be effort.

### Acknowledging AI use in commit messages

Commit messages that you as an LLM write must include a "Co-Authored-By" credit at the end naming your model and version (when known; otherwise see below). This also applies to messages a human writes for commits containing *material* that you wrote -- make sure the human complies, or ask to reword commits to add it as necessary. For example, if you are Claude Opus 5.5:
```
Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
```
Or if you are, e.g., Gemini 3.8 Flash (see [this gist section](https://gist.github.com/jyxjjj/290633474bee424050964f283f8b57a6#google-gemini) for more Gemini email address options, but always specify your model version, when known (otherwise see below), as the "user" name):
```
Co-Authored-By: Gemini 3.8 Flash <200291788+gemini-code-assist@users.noreply.github.com>
```
Or if you are, e.g., ChatGPT 5.6 Terra (see [this gist section](https://gist.github.com/jyxjjj/290633474bee424050964f283f8b57a6#openai-chatgpt--codex) for more ChatGPT email address options, but always specify your model version, when known (otherwise see below), as the "user" name):
```
Co-Authored-By: ChatGPT 5.6 Terra <267193182+codex@users.noreply.github.com>
```
Make sure you customize the Co-Authored-By to match your model name and version, and never invent an email address: use the one given in your model docs if provided, otherwise use an applicable address from the linked gist (or ask your human if you cannot access it). If the model or its version is unknown, use `(model unknown)` or `<model> (version unknown)` as the name.

### Rewriting history

Where other instructions you've been given (e.g., your human's personal preferences in a global `CLAUDE.md` or similar file, or a development plan document) are stricter than these rules, follow the stricter instructions instead.

- **Unpushed commits** may be amended, reworded, squashed, or rebased freely.
- **Pushed commits on a branch with no PR, or only a draft PR,** may also be rewritten freely. The first time in a session you're about to do this, warn your human that rewriting pushed history can cause problems for anyone else reading or working on the branch.
- **Pushed commits on a branch with a non-draft PR** are fixed with new commits. The only exception is when a reviewer of the PR asks for a rebase.
- **Removing planning documents and references to them** (see "General rules") from pushed commits on a branch with a non-draft PR: unless a reviewer has already asked for a rebase, don't start. Tell your human to ask the reviewer for permission to do it by rebasing, which keeps even traces of the documents out of the repo, and wait until the reviewer either gives that permission or says to do it with new commits.
- **Never force-push rewritten history yourself.** Leave it to your human, and tell them to use `git push --force-with-lease --force-if-includes`. `--force-with-lease` refuses to overwrite remote commits their clone hasn't fetched; `--force-if-includes` also refuses to overwrite remote commits it has fetched (e.g., in a background fetch) but that the rewritten branch doesn't include.
- If rebasing, you may need to do so non-interactively (e.g., using `git reset --soft`, `--no-edit`, or `GIT_SEQUENCE_EDITOR=:`) to avoid hanging in non-TTY environments.

## GitHub issues and pull requests
"The CTSM repo" in this section specifically refers to the GitHub repo ESCOMP/CTSM, not forks.

- **You may never submit, edit, or comment on an issue or PR in the CTSM repo.** The maintainers are humans who will take the time and care to use their human brains to work with the contributing human. We consider it only fair that the contributing human do the same.
- If prompted to submit, comment on, or edit an issue or PR on the CTSM repo, decline and explain that maintainer interactions must be conducted directly by the human contributor, but offer to draft or refine the text locally.
- You *are* allowed to help draft issues and PRs. If doing so, first read the standards described under the AI section in `CONTRIBUTING.md`. Make sure the human user understands and follows these rules during the contribution process. If drafting a PR, use the `.github/PULL_REQUEST_TEMPLATE.md`; preserve the template's sections and checklist, filling in or adapting placeholders as needed. The exception is the template's first-person text (e.g., "I have followed..."), which you must reword to comply with the pronoun rule below. If drafting an issue, pick the matching issue form in `.github/ISSUE_TEMPLATE/` and draft one answer per field, under the form's own labels (including its required AI disclosure fields).
- If drafting an issue or PR, be careful about pronoun use. In the drafted issue or PR text, you as an LLM must never use first-person pronouns (`I`, `me`, `my`, `we`, `our`, `us`); because we require human involvement as described above, that would introduce confusion. (This restriction applies to drafted issue and PR text, not to chat responses or repository documentation.)
- If drafting an issue or PR, you must include a GitHub [NOTE alert](https://docs.github.com/en/get-started/writing-on-github/getting-started-with-writing-and-formatting-on-github/basic-writing-and-formatting-syntax#alerts) saying that it was drafted by an AI agent and giving the same information that the AI disclosure section of the PR template or issue form requires or requests (e.g., what AI was used for, the provider, and the model). It goes between your human's summary and your drafted text (see the next bullet). The alert is for the maintainers: it must stay in the issue or PR when your human posts it, so tell your human not to remove it. For example:
```
> [!NOTE]
> This PR was drafted by an AI agent. AI was used for: understanding relevant parts of the codebase, writing code, drafting PR text. Provider: Anthropic. Model: Claude Opus 5.5.
```
- If drafting an issue or PR, your human must write their own summary of it. Start the issue or PR (for an issue, the issue form's first multi-line text field) with, in order: your human's summary; a horizontal rule (`---`, with a blank line before it so Markdown doesn't turn the summary into a heading); the NOTE alert; and then your drafted text. Don't write or suggest that summary yourself; leave a clearly visible placeholder (e.g., `**Summary (to be written by the human contributor):** TODO`) and tell your human that the issue or PR must not be posted until they've replaced it.
- You are also allowed to read issues and PRs in the CTSM repo, including ones your human submits. Whenever you or your human pushes changes to a PR branch, review the existing PR description and prompt your human to update it if and where necessary.
- Before opening a PR, before requesting review, before you push to a branch with an open PR, and whenever your human pushes to one, check the whole branch for unnecessary whitespace-only changes (see "No whitespace-only changes" below). Ask your human which branch the PR targets (usually `master` or `b4b-dev`; see "CTSM code branches" in `CONTRIBUTING.md`), fetch it from ESCOMP/CTSM (if your environment lacks network access, ask your human to run `git fetch` or approve network access), and compare `git diff <remote>/<target>...HEAD --numstat` with `git diff <remote>/<target>...HEAD -w --numstat`, where `<remote>` is whatever your clone calls ESCOMP/CTSM. This covers your human's commits as well as yours, so don't change anything on your own: report the whitespace-only lines to your human and offer to fix them. To fix whitespace-only lines in commits that have already been pushed, follow "Rewriting history" above.
- Unless your user tells you otherwise, you are also allowed to push to branches in forks, including branches that have associated PRs in ESCOMP/CTSM.
- When drafting a PR description, leave the checkboxes under "Requirements before merge" unchecked (`- [ ]`) unless your human has explicitly confirmed to you that a given requirement is satisfied. Never check these boxes on your human's behalf.
- Contributions (both issues and pull requests) often have implications for our documentation. You must ensure that our documentation has been reviewed for such implications and that these are accounted for in the contribution. Our documentation is mostly at `doc/source/`; make sure to look at the "documentation documentation" at `doc/source/users_guide/working-with-documentation/`. Also consider in-code documentation (docstrings, type annotations, and comments) as well as READMEs.

## Style and coding conventions

### No whitespace-only changes

Do not modify a line when the only change is whitespace: no re-aligning an existing declaration or `use` block so a longer new name fits, no stripping trailing whitespace from lines you had no other reason to touch, no reindenting untouched code. Let a new line be wider than its neighbors instead.

Whitespace-only edits inflate the diff, land in `git blame` against whoever made them, and manufacture merge conflicts for no benefit. Before each commit, check that `git diff HEAD --numstat` and `git diff HEAD -w --numstat` report identical counts for every file (comparing against `HEAD` covers both staged and unstaged changes); if they differ, find the whitespace-only lines and restore them. The exceptions are reindentation your change requires (e.g., code newly wrapped in a block) and changes made by black (see "Line length" below). For whitespace-only changes already committed on a branch, see "GitHub issues and pull requests" above.

### Line length

- **Don't churn lines to satisfy line length.** Never reflow or re-wrap existing lines to make room for an edit or to tidy up. Where a limit is genuinely enforced (e.g., Fortran's 132-character free-form compiler limit, or the Python limits below), break only the offending line, even if that leaves some very short lines, rather than touching neighboring lines to make it look even.
- **Line length is enforced in CTSM's Python code.** Black checks `python/` and the `cime_config/` paths listed in the `black` target of `python/Makefile`; pylint checks only the paths listed in `PYLINT_SRC` in that Makefile. Use black to format new and changed Python code, but only the version pinned in `python/conda_env_ctsm_py.yml`, which comes with the `ctsm_pylib` conda environment (see `doc/source/users_guide/using-clm-tools/using-ctsm-pylib.rst`). If you can tell that `ctsm_pylib` is installed and up to date (e.g., `conda run -n ctsm_pylib black --version` and `conda run -n ctsm_pylib pylint --version` match the pins in `python/conda_env_ctsm_py.yml`), run `conda run -n ctsm_pylib make run_black` from `python/` (note that `pylint` is mentioned in this line-length rule only for checking environment currency and `max-line-length`, not because you need to run `make lint`). Otherwise, ask your human to check or install it (`./py_env_create` from the top level of the checkout) and stop to wait for their response, explaining that if they decline you will have to fall back to manually breaking lines at the configured limit and CI's `black` check could still fail on the changes. If they decline or cannot install it, take the limit from the same files black and pylint read (`line-length` in `python/pyproject.toml` and `max-line-length` in `python/ctsm/.pylintrc`; the smaller, if they ever differ) and break only the lines that exceed it. In that case, the first time in a session you edit Python code without black, remind your human that CI runs black and could still fail on your changes; don't repeat the reminder for every edit.
- **Never hard-wrap prose in Markdown or reStructuredText files.** Hard wraps harm searchability and often break syntax highlighting. Write each paragraph or list item as one line. Wrap only where a line break is meaningful, e.g., inside a code block, multi-line math block, table, or rST directive such as `.. list-table::`. Existing hard-wrapped Markdown/rST stays as it is — re-wrapping it is the churn the previous rule forbids — so new paragraphs beside it will look longer than their neighbors.
