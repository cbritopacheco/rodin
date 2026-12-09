# Scientific writing norms

Write for an applied mathematician who can program but has not seen this
construction. Start where that reader has a question. If a level-set function
specifies a boundary, for example, what remains unknown is how the mesh should
move. That difficulty gives the reader a reason to consider a displacement
problem. A general statement about the importance of mesh adaptation does not.

## Voice and claims

- Let the subject identify who or what acts. “The classifier selects the
  interface edges” describes an operation. “We choose a positive weight”
  identifies a modelling decision when other choices are possible. Use the
  imperative for an instruction to the reader. Avoid an editorial “we” where
  the result itself is the subject.
- Preserve the distinction between definitions, assumptions, proved results,
  formal derivations, approximations, and numerical observations. State the
  scope and hypotheses where they affect the claim.
- Do not turn an assumption into an unconditional fact, or a numerical
  similarity into equivalence, validation, or physical agreement.
- Keep attribution visible. A citation must support the statement to which it
  is attached.

## Functional tone

State the mathematical object, operation, conditions and result directly.
Use concise, explanatory prose and sentence-case headings. Repeated contrasts
of the form “this is X, not Y”, conversational warnings and commentary about
what the page does not claim should be replaced by a positive definition,
an explicit scope or an actionable requirement. Keep necessary mathematical
negations, assumptions, failure conditions and supported-backend limits.
State a qualification once, where it affects the construction or result.

Prefer connected prose and reserve colons for lists. Write clarifications,
definitions and consequences as complete sentences. Introduce code and equations
with grammatical prose rather than a label followed by a colon. Use bullet
points for genuinely parallel items. Keep colons required by mathematical
notation, qualified identifiers, URLs, citations and literal program output.
This rule applies to guides, tutorials, captions, headings and API descriptions.


## Mathematical exposition

Introduce an object once, at its first use, with its role and the assumptions
needed there. Let the mathematical problem determine the order, rather than
the order in which the code allocates its objects. Explain the chosen form
before comparing it with alternatives. Keep implementation details beside the
step the reader will perform or the result they help interpret.

Use one name for one object. If a guide introduces the *classified interface*,
do not rename it the *skeleton* in the next paragraph. Unpack noun clusters:
“the quadrature nodes of the reference cell” makes the relation clearer than
“reference cell-quadrature nodes.” Preserve distinctions that affect the
argument, such as a reference cell and its deformed image.

Use `:=` for a definition and `=` for an identity or an equation to solve.
Introduce a parameter by what it controls; give its units or scale where they
affect its use. A displayed equation belongs to its sentence. Introduce the
question it answers and explain the consequence rather than reading the
symbols back. Number an equation only when the text refers to it.
Explain transitions that use assumptions, cancellations, changes of variables,
derivative transfers, or elimination. Make the differentiation variable and
quantities held fixed explicit; absent explicit dependence is not necessarily
independence through a coupled state.

## Numerical realization and results

Connect continuous constructions to what is actually evaluated. Identify the
discrete spaces, representations, principal algorithmic steps, parameters,
tolerances, residuals, normalizations, units, and stopping conditions when
relevant. Distinguish continuous properties from behavior after
discretization, interpolation, quadrature, or remeshing.

Each experiment should answer an identifiable question. State what changes,
what is held fixed, the measured quantity, reference, sign convention,
normalization, and remaining confounders. Define norms on their actual spaces
and domains, and distinguish a norm of a difference from a difference of norms.
Separate observation from interpretation; explanations should be identified as
such unless the evidence establishes causation.

Use the results paragraph to answer the experimental question. Put parameter
grids and detailed measurements in tables; quote a number in prose when its
value matters to the conclusion. Captions identify the quantities, panels,
symbols and conditions needed to read the figure. Discuss what the comparison
shows in the text.

## Doxygen layout

Documentation comments place the brief on its own line, separate the longer
description with a blank line, and use Markdown section headings separated
from the surrounding text by blank lines. Use this layout for new and revised
documentation throughout the project:

```cpp
/**
 * @brief A concise description.
 *
 * The full description introduces the mathematical object and its role.
 *
 * ## Architecture
 *
 * The implementation stages and their invariants are described here.
 */
```

Keep focused code snippets beside their explanations. Link complete programs
to their generated example source pages with `@ref`; avoid repeating the full
program at the end of a tutorial.

Retain Doxygen mathematical delimiters for rendered expressions and explicit
links to public concepts. A layout change must not discard assumptions,
contracts, mathematical content, or existing cross-references.

## Figure typography

Use the site's bundled Manrope font for figure titles, captions, axes and
legends. Write mathematical expressions in TeX, including labels inside
figures. Mathematical glyphs use the Computer Modern LaTeX font; prose retains
Manrope. Use high-contrast lettering adapted to the light and dark themes. Use `examples/plot_style.py` for Matplotlib figures and the shared
ParaView renderer's Manrope font file for scientific field plots. Keep
backgrounds transparent, include mesh edges when they clarify the field,
and reserve space for labels and color bars. Use Turbo for solution fields
and numerical plots, including curve colors sampled from Turbo. Retain common
field ranges in comparisons. Categorical regions and mesh outlines keep their
consistent categorical colors.

Export comparisons as individual panels and group related figures with
`rodin-mesh-stages`. Use two panels per desktop row, center the final panel
when the count is odd, and stack panels on narrow screens. Frame each pair
together, including its captions. Standalone figures can use up to 36rem of
the content width. Trim empty figure margins so that plots and meshes use
the available space. Keep each caption with its panel.
Plot P0 fields using one value and flat color per original cell; preserve the
point/cell data association of all exported fields and the cell-local samples
of discontinuous higher-order fields.

Documentation videos must be encoded at **30 or 60 fps**, with **30 fps** as
the default. Preserve simulation-time playback when interpolating or resampling
recorded snapshots. Keep transparent backgrounds with alpha-capable WebM/VP9.

## Editing checklist

Read the paragraph immediately before each new construction. What does the
reader still need to know, and does the next sentence answer it? Cut repeated
motivation before cutting the reason for a modelling choice. Check that the
revision preserves assumptions, API contracts, attribution and the strength
of each claim.
