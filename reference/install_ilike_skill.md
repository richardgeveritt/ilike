# Install the ilike skill for AI coding agents

Copies the agent skill that ships with ilike (a `SKILL.md` file and a
script that checks model files) into a folder that an AI coding agent
reads skills from. The skill tells the agent where the ilike
documentation is, which example files to start from, and to check every
file it writes with
[`check_ilike_model`](https://richardgeveritt.github.io/ilike/reference/check_ilike_model.md).

## Usage

``` r
install_ilike_skill(path, overwrite = FALSE)
```

## Arguments

- path:

  The folder of skills. The skill is written to `path/ilike`.

- overwrite:

  If TRUE, replace a skill already installed there (for example after
  updating the package).

## Value

The folder the skill was written to, invisibly.

## Details

Agents read skills from different folders: for Claude Code, a skill for
all your projects goes in `~/.claude/skills` and one for a single
project in `.claude/skills` inside it; see your agent's documentation
for others.

## Examples

``` r
if (FALSE) { # \dontrun{
install_ilike_skill("~/.claude/skills")
} # }
```
