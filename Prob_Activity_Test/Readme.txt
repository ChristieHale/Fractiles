Probability of activity: three fault systems at Memphis, a clustered sequence
(Prob Activity 0.9), a fault with two activity rates (0.5) and a fault that is
always active (1.0), with two GMMs (0.5 / 0.5) and two periods.

HAZ multiplies each source's hazard by its probability of activity. The
fractile program must instead include or leave out the source in each sample,
with its hazard divided by that probability when it is included. Every sample
is one of 12 curves with known weights (GMM x cluster on or off x fault off or
one of its two rates), so the fractiles and the mean are checked against the
exact distribution. Mean hazard: as in HAZ (out3).
