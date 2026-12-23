# Coding style
The project enforces a consistent coding style through [`clang-format`](https://clang.llvm.org/docs/ClangFormat.html).
The git hooks to conform the code to the style before any commit should be installed by typing `pre-commit install` once
every time the repository is cloned (requires a working installation of [pre-commit](https://pre-commit.com/#install)).

You can run all the `pre-commit` hooks before committing the code via `pre-commit run --all` or
`pre-commit run --files <file paths>` to avoid having to stage the files twice.

# Branches, merge requests and tests
The `main` branch is developed on the CERN GitLab ([tpajero/charm-fitter](https://gitlab.cern.ch/tpajero/charm-fitter))
and mirrored to GitHub, where it is read-only.
- **On GitLab**, open a merge request into `main`. Everything merged into `main` becomes public, commit messages
  included. The other branches stay (private) on GitLab.
- **On GitHub**, open a pull request as usual. A maintainer will import it into GitLab and merge it there, and `main`
  will then be updated on GitHub too.

Each branch is built and tested together with [GammaCombo core](https://github.com/gammacombo/gammacombo) (branch
`charm-fitter`): in the pipelines of this project for GitLab branches, and in those of `gammacombo/core` on the CERN
GitLab for GitHub branches (started by a GitHub Action). The branches of forks are tested only once they are imported
into GitLab. The check shown on GitHub only means that the pipeline has *started*: the results are on GitLab, and seeing
them may require access to `gammacombo/core`, so ask a maintainer if you can't open the link.

## Importing a pull request from GitHub (for maintainers)
1. Fetch the pull request number `<N>`, which works for forks too, and read the changes **before pushing them**: the
   pipeline will run this code inside the private GitLab project. Here `origin` is the GitLab repository.
   ```bash
   git fetch origin
   git fetch https://github.com/tpajero/charm-fitter.git pull/<N>/head:pr-<N>
   git diff origin/main...pr-<N>
   ```
   Don't use `git log -p` for this, as it doesn't show the changes made in merge commits.
2. Update the branch with `git switch pr-<N> && git merge origin/main`. Otherwise, a branch started from an old version of
   `main` could use an outdated `.gitlab-ci.yml`, and its pipeline could pass without testing its code.
3. Push the branch to GitLab with `git push origin pr-<N>`, and open a merge request into `main`.
4. Once the pipeline passes, squash and merge. Credit the author by ending the commit message with
   `Co-authored-by: Name <email>`, as given by `git log --format='%an <%ae>' origin/main..pr-<N> | sort -u`.
5. Once `main` is updated on GitHub, close the pull request with a link to the new commit. GitHub doesn't mark it as merged
   by itself, since squashing creates a different commit.

If the author adds commits in the meantime, read them and update the branch on GitLab:
```bash
git fetch https://github.com/tpajero/charm-fitter.git pull/<N>/head
git diff pr-<N>...FETCH_HEAD
git switch pr-<N>
git merge FETCH_HEAD
git push origin pr-<N>
```
