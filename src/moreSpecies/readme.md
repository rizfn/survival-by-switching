# More species

The previous analysis, such as [the predator-prey model](../3paramLogisticLV/), typically uses 2 specieis.

However, what happens to this behavior when you have more species?

Two models, each in its own folder with its own readme.

### [`2specEmbedding`](2specEmbedding/) — put the working pair inside a bigger community

The referee's literal question. Keep the two-species pair exactly as it is, surround it with $S$
extra species interacting with it at total strength $\sigma$, and see whether the effect survives.

*It does, and community size turns out to be irrelevant.* The curves for $S=4\dots128$ lie on top
of each other; only $\sigma$ matters. The boost switching gives stays pinned at its two-species
value $1/6$ no matter what the community does — what decays is the *margin*, because a randomly
embedded species is usually a much deeper loser to begin with. There is an exact formula for the
boost in any number of species.

### [`generalizedLV`](generalizedLV/) — does it happen on its own?

No engineered pair. Take a random community of $S$ competing species, find the ones it kills off in
*both* environments, and ask whether switching lets any back in.

*It does, for most of them.* At $S=64$ with moderate competition, $14\%$ of species die in both fixed
environments and $84\%$ of those come back when the environment flips. The reverse — a species that
lives in both but dies when they alternate — almost never happens. The environment only has to flip
at rate $\alpha_c\approx0.005$–$0.02$, far slower than the species' own growth rates, because what
must be outrun is a species actually dying out rather than the community settling; by
$\alpha=10^{-4}$ nothing is saved at all. Random switching works too, but needs to be five to a
hundred times faster than regular switching, the gap widening with community size.

*Diversity helps.* Comparing communities that eliminate the same fraction of their species, the share
that switching brings back climbs with size — $0.53,\,0.75,\,0.91,\,0.99,\,1.00$ for $S=16\dots256$.
The share it *fails* to rescue falls off exponentially in the number of species, so in a large enough
community essentially every species the fixed environments kill is saved by switching. The effect
needs genuinely competitive interactions — make them zero on average and it disappears, as in
[`randomMatrix`](../randomMatrix/).

*And it can be derived.* A small set of self-consistent equations, solved without simulating any
community, reproduces both the fraction eliminated and the fraction rescued to about $3$–$4\%$ across
five community sizes.

### The common bookkeeping

A species is rescued when the **boost** from switching exceeds the **depth of the hole** it is in —
how badly it loses in each static environment. Everything we found is about which of those two the
community moves. It never changes the boost by much; it only changes the hole. Stronger interactions
deepen it (01), and more species at fixed total interaction shallow it (02).