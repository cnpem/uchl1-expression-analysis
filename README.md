# expression-analysis

Agent skill for comparing AlphaGenome-predicted regulatory and expression effects across every SNV in a human gene's regulatory window (GRCh38) between target and control tissues or cell types (UBERON/CL), with an interactive marimo dashboard in which the researcher chooses the groups, the question and the filters.

> **Research use only.** All outputs are predicted molecular impacts used to prioritise experiments, never measurements, clinical classifications or diagnoses.

This repository holds two skills:

| Skill | What it is for |
|---|---|
| [`expression-analysis`](skills/expression-analysis/SKILL.md) | the analysis itself |
| [`alphagenome-skills-setup`](skills/alphagenome-skills-setup/SKILL.md) | prepares the computer for it (and for `splicing-analysis`), for researchers who never used a terminal |

## Demo: GBA1

A real session with the skill, on the question "which variants in the GBA1 promoter change predicted expression in
the substantia nigra and not in the liver?" (the researcher is simulated, from the skill's end-to-end evaluation).
The agent explores the gene, recommends a window, asks for the window, groups, prediction types and direction, then
shows how many variants each threshold would keep and lets the researcher choose. In Portuguese, 1:30, no narration;
click the image to play.

[![Demo video: the GBA1 session](https://romulorcruz.github.io/gba1-expression-demo/video/poster.jpg)](https://romulorcruz.github.io/gba1-expression-demo/video/demo_gba1.mp4)

## Installation (local)

> **Not distributed yet.** These skills have no public release: `npx skills add <repository>` is not the way to get
> them. Install them from a local copy of this repository, as below.

### 1. Get a copy

Either clone this repository

```bash
git clone https://github.com/cnpem/uchl1-expression-analysis.git
```

or download it from the repository page (**Code → Download ZIP**) and unzip it.

### 2. Copy the skills into your project

The agent app only lists skills kept in its own folder inside the project you open with it:

| Agent app | Folder inside your project |
|---|---|
| Claude Code | `.claude/skills/` |
| Antigravity, Codex, Cursor, Gemini CLI, OpenCode | `.agents/skills/` |

Copy both skill folders there. For Claude Code, with the copy in `uchl1-expression-analysis` and your project
in `my-project`:

Windows (PowerShell):

```powershell
New-Item -ItemType Directory -Force my-project\.claude\skills
Copy-Item -Recurse uchl1-expression-analysis\skills\expression-analysis my-project\.claude\skills\
Copy-Item -Recurse uchl1-expression-analysis\skills\alphagenome-skills-setup my-project\.claude\skills\
```

macOS / Linux:

```bash
mkdir -p my-project/.claude/skills
cp -R uchl1-expression-analysis/skills/expression-analysis uchl1-expression-analysis/skills/alphagenome-skills-setup my-project/.claude/skills/
```

For the other apps, use `.agents/skills` instead of `.claude/skills`. A copy kept anywhere else (for example a
`.skills/` folder, or `.agents/skills/` when the agent is Claude Code) is not listed among the agent's skills, and the
agent then answers with the dependency skills alone, choosing windows and tissues without the researcher.
`expression.py check` warns when the skill is in no agent's folder.

### 3. Let the setup skill prepare the computer

Open the agent in `my-project` and ask, for example, "prepare my computer to use expression-analysis". The
`alphagenome-skills-setup` skill checks what is there and installs each missing piece (uv, Node.js, the public
dependency skills, the terms of use, the AlphaGenome key in the project's `.env`) only after you approve that item,
then runs `check` and the offline `reproduce`. It finds `expression-analysis` already in place and leaves it as it
is. Details in [`skills/alphagenome-skills-setup/SKILL.md`](skills/alphagenome-skills-setup/SKILL.md).

### Updating

Get the new copy (`git pull` in the clone, or a new ZIP) and copy the two folders again over the old ones.

## Prerequisites & Dependencies

Run the prerequisite check (it names what is missing and never installs anything; the `alphagenome-skills-setup` skill installs it, one approved item at a time):

```bash
uv run skills/expression-analysis/scripts/expression.py check
```

External dependency skills (installed separately by the researcher as needed):
- From `google-deepmind/science-skills`: `uv`, `credentials`, `alphagenome-variant-impact-score`, `alphagenome-single-variant-analysis`, `alphagenome-atlas-website-links`, `embl-ebi-ols`, `ensembl-database`
- From `K-Dense-AI/scientific-agent-skills`: `alphagenome`

Set `ALPHAGENOME_API_KEY` in the project's `.env` (the only place the key is read from; keep `.env` out of git) and create the required `.licenses/` acknowledgement files only after reviewing each dependency's terms of use. The setup skill guides both.

## Quick Start

Reproduce the bundled UCHL1 reference study offline:

```bash
uv run skills/expression-analysis/scripts/expression.py reproduce --reference uchl1 --keep /tmp/uchl1-demo
uv run skills/expression-analysis/scripts/expression.py dashboard --study-dir /tmp/uchl1-demo
```

See [`skills/expression-analysis/SKILL.md`](skills/expression-analysis/SKILL.md) and [`skills/expression-analysis/references/workflow.md`](skills/expression-analysis/references/workflow.md) for the complete 14-step workflow.

## What the numbers mean

Every quantity the pages show is defined once in [`assets/terms.yaml`](skills/expression-analysis/assets/terms.yaml), with its name in Portuguese and English, formula, unit and source; [`references/glossary.md`](skills/expression-analysis/references/glossary.md) is generated from it (`expression.py terms --write-glossary`), and [`references/interpretation.md`](skills/expression-analysis/references/interpretation.md) explains how each score is computed and what the model does not establish. `expression.py terms` checks that the code and the documentation use only the registry's names.

## Versions

The skill version is `metadata.version` in [`SKILL.md`](skills/expression-analysis/SKILL.md); each study records it in its manifest and report. What changed in each version, and the versioning rules, are in [`CHANGELOG.md`](CHANGELOG.md). Released versions are tagged `vX.Y.Z`.

`alphagenome-skills-setup` has its own version (`metadata.version` in its [`SKILL.md`](skills/alphagenome-skills-setup/SKILL.md)) and
[changelog](skills/alphagenome-skills-setup/CHANGELOG.md); its tags are `setup-vX.Y.Z`.

## Notes on Reference Data & License

- Code and skill documentation in this repository are licensed under the MIT License ([`LICENSE`](LICENSE)).
- `skills/expression-analysis/assets/reference/uchl1/raw/` contains bundled reference outputs (AlphaGenome Atlas, Ensembl, EMBL-EBI OLS4) used for offline reproduction. Verify AlphaGenome redistribution terms before sharing publicly.
