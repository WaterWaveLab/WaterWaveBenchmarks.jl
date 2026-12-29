// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#set cite(form:"prose")
#show outline: set text(size:9pt)
#show: manual.with(subtitle:"The price of accuracy",opening:[
  Two solvers receive the same wave, the same clock and the same tolerance. Counting calls to the nonlinear term seems to settle the choice. Now ask what it costs to finish within one part in a million of the same answer. The order reverses.

  #drawing("switch",placement:none,width:100%,caption:[Two sweeps on the wave #raw(number("wave")). On the left the vertical line fixes the local tolerance. On the right it fixes the final error. Filled symbols mark the resulting costs. Both horizontal scales tighten to the right.]) <fig-switch>

  WaterWaveBenchmarks lets a new solver enter this experiment. The wave, reference answer and error must agree before a count has meaning. The two curves here were selected to expose the difference between the questions. They tell us nothing about how frequently such a reversal occurs.
],guide:[
  *Reading paths.* To measure a solver, set up as in @repeat and begin at @visitor. A solver of real waves with transforms of its own finds a model in @samples. For whole solvers on exact basins, sloping beaches, dam-breaks, steep beds or dispersive solitary waves, start with the fourteen benchmarks in @analytical, the solver-agnostic tools in @solvers and the four end-to-end studies in @tutorials. The web page #link("https://waterwavelab.org/docs/WaterWaveBenchmarks/first-solver.html")[Write a first solver] starts from an equation. To interpret a published table, start at @trust and check @estimate. For a new problem, choose the physical effect in @waves and follow @new.
])
= What did the two solvers buy? <fairness>

Look down the calls column first. Each solver has done enough work to satisfy its own controller. Yet the errors beside those counts straddle the requested accuracy. Comparing the calls alone rewards a calculation that missed the target.

#align(center)[#numbers-table("fair",compact:true)]
The wave is #raw(number("wave")). Each row starts with one actual run. Only the last column estimates a cost, rounded to whole calls, following the work-precision comparison standard of #cite(<Hairer1993a>,supplement:[§II.10, pp. 249--253, Figs. 10.5--10.6]). Both rows measure the error against the same final state on the same grid. A tolerance asks a solver to control an estimate made during a step. How these errors accumulate depends on the wave and the method. Even the units of an absolute tolerance can depend on the field.

== Read a saved experiment <read>

Start Julia with `julia --project=comparisons` in the WaterWaveBenchmarks directory after the setup in @repeat. The script below reads the solitary packet. It uses the same reader as the reports. Sorting by the first target is automatic. A method without a qualifying run still has a row.

#example("read")

For the opening case use #raw(":"+number("wave")) in place of `:soliton`. Match each method and setting in `runs` with the first five columns. The third entry of a price row holds the cost for the first requested error. The raw table holds one row per setting. Keep the raw rows. A price alone cannot show whether the crossing is steep, whether a smaller step failed or whether a method ran out of work.

*Why this example?* Look for two runs at the same tolerance among $10^(-4),10^(-5),10^(-6)$ on one wave. Require a finite positive error on both sides of the target in each price bracket and increasing positive costs. Restrict method labels to 22 characters for the drawing. Let the cheaper run miss the target and the more expensive one hit it. Among reversals maximise the smaller of the two advantages, the ratio of direct counts and the inverse ratio of prices. This selects a clear illustration, without estimating how often the order reverses.

== Decide what to hold fixed <question>

For a comparison of time integrators, let both methods call the same spatial equation. Keep the representation, parameters, initial coefficients, precision, output time and target identical. For a comparison of whole solvers, choose common physical observations and charge for the work needed to deliver them, separating grid truncation from temporal integration as in #cite(<Roache1997>,supplement:[p. 123]). A nonlinear call on a larger grid may cost much more. In that experiment, elapsed time and an error that includes space can answer a better question.

The rest of this book follows a wave from a physical field to a row of the table. The conditions that make the row meaningful also tell us when to leave its price blank.

#include "waves.typ"
#include "analytical.typ"
#include "trust.typ"
#include "cost.typ"
#include "score.typ"
#include "solvers.typ"
#include "tutorials.typ"
#include "join.typ"
#pagebreak()
= Public names <names>
#reference()
#pagebreak()
#set text(size:10pt)
#set par(leading:0.45em)
#bibliography("/refs.bib",style:"/WaterWaveDocs/references.csl",title:"Sources")
