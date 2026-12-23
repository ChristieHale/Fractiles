# Fractiles

Computes hazard fractiles and the mean hazard by Monte Carlo sampling of the
epistemic branches of a HAZ run (versions 45.1 to 45.4 fault files; out1 from
HAZ 45.3 and 45.4). It reads the HAZ run file (GMM weights), the fault file
(seismic source branches and weights) and out1 (each source's branch curves).

## Build

```
mkdir build
cd build
cmake ..
make
```

## Run

```
Fractiles
```

and enter the fractile run file name. See `Reference_Test/Fractiles/Input/Run_Fractiles.txt`.

In the UHS table, a negative value flags a fractile curve that does not cross
the hazard level within the test ground motions: minus the highest test
ground motion if the curve is still above the hazard level there, minus the
last ground motion with non-zero hazard if the curve drops to zero first, or
minus the lowest test ground motion if the curve is already below the hazard
level there.

## Probability of activity

A source region (fault system) with a probability of activity below 1 is
included in that share of the samples and left out of the others. HAZ
multiplies the hazard in out1 by the probability, so the mean hazard is the
same. Versions before December 2026 gave every sample the hazard multiplied by
the probability, which left out this uncertainty.

## Clustered sequences (source type 8)

A cluster member is read as source type 1. In out1, HAZ writes zeros in the
members' blocks and, after the last member, the cluster's branch curves for
each segmentation model of its fault system (for example each combination of
alternative geometries), numbered after the last source. The program samples
the cluster as one source: it draws a segmentation model and one branch (the
members' branches are matched by index), and adds that curve.

A fault system may also hold ordinary segments besides the members (for
example an out-of-cluster alternative), and a segmentation model may include
members, ordinary segments, both or nothing. For such a system the program
draws a model, adds the cluster's curve for it (zero if it includes no
member), and adds the ordinary segments it includes as usual.

## Virtual ruptures (source types 9 and 10)

They are read as source types 3 and 2, skipping the strike distribution and the
type 10 edge flags. If the run uses HAZ's Gulf Coast (GCR) adjustment, the
fractiles leave out the uncertainty between its models and regions; the mean
includes it.

## Tests

`Reference_Test`, `PEER_Verification_Test`, `Cluster_Test`,
`Cluster_Geometries_Test`, `Cluster_InOut_Test`, `Source_Types_Test`,
`Virtual_Ruptures_Test` and `Prob_Activity_Test` each hold a Hazard case (HAZ inputs and outputs) and a
Fractiles case. From `scripts/`:

```
FRACT_BIN=../build/Fractiles python -m pytest test_reference.py
```

Setting `HAZ_BIN` to the HAZ executable also reruns the Hazard cases (a few
minutes) and compares their out1 and out3 files.
