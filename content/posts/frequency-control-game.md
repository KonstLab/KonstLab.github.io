+++
title = 'Frequency Control Game'
date = 2027-01-01
draft = false
+++

Act as the secondary controller explored in [eigenvalues-discrete-control](https://konstlab.github.io/posts/eigenvalues-discrete-control/).

Your goal is to keep the generator frequency at 1 p.u. while the active load changes randomly.

See the linked post for the full system dynamics. In this game:
- The simulation time step, the governor output filter time constant, inertia, and droop are fixed at $dT=10$ ms, $T=0.05$ s, $H=1.5$ s and $D=0.04$.
- The active load $P$ is hidden and changes to a random value between 0 and 1 p.u. at random intervals of 2-5 seconds. The random sequence is seeded from the current time when you start.
- You can tune $K_p$, $K_i$, and $P_{ref}$ while the simulation is running.
- After the first 2 seconds, the score is based on the cumulative mean absolute error $\text{MAE}(t)=\frac{1}{t}\int_0^t|1-\omega(\tau)|d\tau$ as $\text{Score}(t)=\max(0,1-\text{MAE}(t)/{0.015})$. The score is between 0 and 1. A score of 1 corresponds to frequency staying at 1 p.u.; an average deviation of 0.015 p.u. or greater gives a score of 0.

{{< frequency-game >}}
