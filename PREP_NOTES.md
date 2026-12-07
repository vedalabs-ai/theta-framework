# Preparation notes — Theta Framework preprint

Prepared locally December 6, 2026, from Google Docs. **Not yet pushed to GitHub.**
Source repo (intended): `vedalabs-ai/theta-framework`.

## Sources

| File in this package | Source Google Doc | Source words* | This file |
| --- | --- | --- | --- |
| `manuscript.md` | "ArXiv Copy of THE THETA FRAMEWORK:" (ID `11XYEaYdLhr0rPY3gMns0wGI6qgdlgLfv9FlQ7BHA-l8`) | 5,541 | 5,766 |
| `essay.md` | "V1 The Unified Game of Reality- Why Consciousness Created Physics" (ID `1FwgdZUmx7TzbYxsmw-wvL3IYvQQOsGFGVFyv_dtkGRY`) | 2,259 | 2,298 |
| `README.md` | New, written for this preprint | — | 729 |
| `LICENSE` | New, CC BY 4.0 (short form) | — | 139 |

\* Source word counts are from the plain text extracted from the Google Docs,
including LaTeX preamble / bibliography for the manuscript. The packaged
word counts are slightly higher because of the added front matter, AI-use
note, source note, and reference annotations (manuscript) and title block
(essay). No body text was added to either document.

## What was changed vs the Google Docs

### manuscript.md

1. **Format only:** LaTeX source converted to Markdown. Preamble
   (`\documentclass`, `\usepackage`, `\title`, `\author`, `\date`) removed
   and replaced with a Markdown title/author block. `\section` /
   `\subsection` became `##` / `###`; `\cite{...}` became `[key, ...]`;
   `\textit` / `\textbf` / `\texttt` / `\url` converted to Markdown
   equivalents; the two LaTeX tables became Markdown tables; the
   `thebibliography` environment became a bulleted reference list.
   All sections (§§1–8), the abstract, keywords, references, and the
   appendix table of core concepts are preserved.
2. **Tables repaired:** the conversion initially dropped the header row
   and first data row of both tables (a `\toprule` parsing artefact).
   Both were restored by hand from the source: Table 1 now has its
   Element / Definition / Physical Correlate header plus Freedoms,
   Barriers and Purposes rows; Table 2 now has its Concept / Definition /
   Layer header plus the Theta (θ) row.
3. **AI-use declaration — ADDED, not corrected:** this version of the
   manuscript (Doc 5) contained **no AI declaration and no AI footer at
   all**. The false "No large language models were used for generative
   content creation" declaration flagged in the earlier review was in
   other files (Docs 6, 10, 11, 14), not in this one. A new, honest
   declaration was added at the top of `manuscript.md`: LLMs were used
   during drafting and structuring, including in the discussion that
   generated the framework's structure and wording; they were not used
   to produce data, calculations, or citations, and no AI output is
   presented as independent evidence or proof. **No AI footer text was
   found in Doc 5, so none had to be removed.**
4. **Weak sources — downgraded, not deleted:** two cited sources are
   not peer-reviewed and are now annotated in the References and flagged
   in the header note:
   - Kastrup (2018) — *Science and Nonduality* website (online essay).
   - Matloff et al. (2017) — NBC News article.
   They were kept (deleting them would have broken in-text citations)
   and marked "background only, not scientific evidence".
5. **No de-duplication was needed in this version:** Doc 5 has 36
   references with no duplicated entries. The duplicated Kumar SSRN
   references flagged in the earlier review were in Doc 6, not Doc 5.
6. **Word count:** no false word/page claim was present in Doc 5 itself
   (the "22 pages, 9,800 words" claim was in a cover letter, Doc 8,
   which is not included). The true count is stated in the README
   (~5,700 words including front matter and references).
7. **Nothing invented:** no equations, predictions, citations, data,
   or references were added. Claims are intact as written, including
   the parts the review criticised (enturbulation as axiomatic,
   §7.4's indirect implications, the hard-problem inversion).

### essay.md

1. **Format only:** plain text converted to Markdown; Prologue, Parts
   I–X, Epilogue and Afterword became `##` headings; the title/author
   block was replaced with a Markdown header. All body text, including
   the Afterword's note on sources, is preserved verbatim.
2. **No AI footer was present in Doc 12**, so none was removed.
3. No claims were softened or strengthened.

## What was deliberately NOT included

- "Request for arXiv Endorsement in physics" (Doc 4) — contains a live
  arXiv endorsement code. Must never be published.
- Cover letters / submission letters (Docs 8, 10, 14) — contain
  placeholders, a truncated reviewers list, and a false 22-page /
  9,800-word claim.
- "Where to submit" (Doc 7) — AI-generated venue ranking with errors
  (wrong *Foundations of Physics* editor, untranslated Chinese text).
- Other manuscript versions (Docs 6, 9, 11, 13) and the Hebrew draft
  (Doc 3) — duplicates / incomplete drafts; Doc 5 was chosen as the
  single canonical manuscript.
- "How Theta as the base came about discussion" (Doc 1) and
  "Real-life applications…" (Doc 2) — the discussion transcript and
  the spectral-triple fragment. Not included as files, but see below:
  they contain the only mathematical lead in the project.

## Left unresolved (for the author / next step)

1. **No equations, no falsifiable prediction, no data.** Unchanged —
   that is the state of the manuscript, and the README says so plainly.
2. **Enturbulation is axiomatic by design** (§3.2). A reviewer will
   call this a word, not a mechanism. No fix was attempted; fixing it
   requires new work, not editing.
3. **Reference quality:** beyond the two downgraded sources, the
   bibliography still leans on two SSRN preprints by S. Kumar (2024)
   and an FQXi essay, and only ~15% of dated citations are from
   2020+. No references were added or removed.
4. **The spectral-triple lead is not in the manuscript.** Doc 1 sketches
   Theta as a spectral triple (𝒜, ℋ, D), enturbulation as modular flow,
   and physics as the spectral action — but no calculation is done
   anywhere, and none of it appears in Doc 5. If the author wants a
   physics paper, that is the work to do next: one concrete model
   (e.g. the noncommutative torus), one computed term, one quantitative
   prediction that differs from standard physics.
5. **Zenodo DOI not yet minted.** The README reserves a place for it.
   Mint it after the first push, via Zenodo's GitHub integration.
6. **Journal submission is not recommended now** (see README). Realistic
   first targets, reframed as philosophy of physics / metaphysics, are
   *Journal of Consciousness Studies* or *Mind and Matter* — only after
   the limitations section and reference fixes above are addressed.
