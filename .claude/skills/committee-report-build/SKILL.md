---
name: committee-report-build
description: How to build a new version of the thesis committee report (Word docx + pdf) for the lizard aDVR project from its Markdown content file and figure panels, check it, and hand it to the user. Use whenever the committee report is edited, rebuilt or reviewed.
---

# Committee report build (thesis committee, 15 Dec 2026)

Folder: `W:\Large_scale_mapping_NP\Paper_figs\Committee_report\`. The build kit is in `_build\`: read `_build\HANDOFF.md`
first for the current state.

## Rules
- **The user edits the text in Google Drive** (folder `1mbsT_CWJ3KrVSNI1X2SLOJGi-mXVsCw9`; latest docx there). Before
  writing a new content file:
  1. check the Drive file's `modifiedTime`;
  2. read it;
  3. carry every user edit into the new `content_vN.md`.
  Never rebuild from an older md over the user's text.
- **Versions:** write `CommitteeReport_<date>_vN.docx/.pdf` with a new N. Never overwrite an earlier version
  (Drive may hold a vN of the user's own). Check for `~$` lock files first.
- **Every result claim carries its number** (user, 2026-12-03): counts with their denominator, fraction, estimate [95% CI], p, n units / animals, in the same sentence ("most units" -> "470 of 688 responsive units (68%)"). If no panel or CSV gives the number, flag the claim to the user instead of leaving it unquantified.
- **Numbers** come only from panels, analysis CSVs/structs, CLAUDE.md, the deck notes or the methods. Post hoc results stay
  flagged. Run `numcheck.py` after every text edit.
- **Panels** follow the `report-figure-panels` skill:
  - never stretched or rescaled;
  - one letter per panel;
  - fixed print scale k = 0.62 (`rep:` panels).
- Times for the user are in Colombia time (the machine is in Israel, UTC+2).
- Concise text in the user's style: "we"; findings told panel by panel; statistics in parentheses (estimate [95% CI], p,
  n units / animals, leave-one-animal-out count).

## Steps
1. `content_vN.md`: copy the previous version, apply the user's Drive edits and the agreed changes. FIGURE block syntax is in
   its BUILD SPEC comment:
   - `rep:<prefix>` = `_build\panels_vN\<prefix>_*.png` at native size x 0.62;
   - `deck:S:k` / `deck:S:@L,T` = a picture from the talk deck;
   - `file:NAME` = `Paper_figs\NAME`.
2. Panels: drivers `visualStimulationAnalysis\paperFigures\report\ReportFigN.m`. Mechanical redraws can go to Sonnet
   agents, one at a time, because there is one MATLAB desktop session and the MCP call limit is ~2 min; brief =
   `_build\AGENT_BRIEF_common.md` + this skill pair.
3. Extract and build (in `_build`, Python `C:\Users\Mark_S13\anaconda3\python.exe`, WITHOUT `-I` so python-pptx loads; numpy
   is broken in that install; never install packages):
   `CONTENT=content_vN.md SPLIT_FIGS=<labels allowed to split across pages> python parse_extract.py`, then
   `python build_docx.py <out.docx> --pdf`.
   - Word COM; documents are closed and Word quit in `finally`; never kill processes.
   - A row of fixed panels wider than the text is an error: fix the row layout in the md.
4. Checks, both must be clean:
   - `python checks.py <docx>`: citations both ways, legend letters, text identical to the md;
   - `python numcheck.py`: every number traceable, except slide numbers in panel specs.
5. Render: `render.ps1 -Pdf <pdf> -OutDir <scratch> -Width 1000`. **Look at every page** (stretching, blank panels,
   legends, page breaks).
6. Update `_build\HANDOFF.md` (state, open items) and tell the user what changed, what is unverified and what needs them.
   Nothing is committed unless the user asks.
