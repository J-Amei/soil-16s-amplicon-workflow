# Soil 16S Amplicon Workflow — Codex Skill & Demo Results

This repository hosts the GitHub Pages site for the `soil-16s-amplicon-workflow` Codex skill and the analysis results from two official demo datasets.

## Pages

- `index.html`: skill overview, pipeline steps, quick start
- `results.html`: interactive results from EasyAmplicon GSA CRA002352 and microeco `soil_microb`
- `skill.html`: documentation for the Codex skill
- `skill/soil-16s-amplicon-workflow/`: downloadable skill source (`SKILL.md`, scripts, references, UI metadata)
- `assets/soil-16s-amplicon-workflow.zip`: packaged skill archive

## Skill installation

Download `assets/soil-16s-amplicon-workflow.zip` and extract it to your Codex skills directory, typically:

```text
~/.codex/skills/soil-16s-amplicon-workflow/
```

The skill runs the EasyAmplicon 2 short-read workflow and microeco downstream analyses. See `skill/soil-16s-amplicon-workflow/SKILL.md` and its `references/` for setup, parameters, output schema, and validation details.

## Demo data attributions

- EasyAmplicon official pipeline test data: Genome Sequence Archive (GSA) [CRA002352](https://ngdc.cncb.ac.cn/gsa/browse/CRA002352), used by the EasyAmplicon / EasyMicrobiome publications.
- Farmland soil dataset: `soil_microb` bundled with the [microeco](https://github.com/ChiLiubio/microeco) R package (DOI: 10.1007/s11104-024-06847-9).

## Local preview

The site is fully static and uses relative links; open `index.html` directly or serve this folder with any static HTTP server.
