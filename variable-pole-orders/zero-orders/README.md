# Varying the numerator zero order

Allowing the even zero order $z$ in the variable-pole kernel to fall to zero improved the best observed normalized real-value gap from 30.8510 to **11.4667**. The gap stayed positive at every scored input. The minimizing input in this search was $n=5,K=10,z=0$ with pole orders $[4,4,4]$ on the positive half-axis. These are finite measurements for a specific family. [Kernel, normalization and degree controls](../README.md)

For $d=\deg Q\ge8$ the score is $(\log|Q(\zeta(7))|-F_d)/(d\log d)$, where $F_d$ is the logarithm for the degree-matched Fauzan reference. Negative values would improve on that reference.

| Input family | Configurations submitted | Scored after replay | Lowest score |
|---|---:|---:|---:|
| Previous variable-pole study | 161 | 156 | 30.85097 |
| Random configurations | 600 | 362 | 28.37440 |
| First structured search | 600 | 600 | 30.71905 |
| Third structured search | 600 | 367 | 11.46675 |
| Follow-up with $n=11$, $z=0$ and only quartic poles | 112 | 112 | 18.62245 |

The original comparison scored 114 previous rows and 295 random rows. Joining the complete degree-control table gives 156 previous rows. A decimal formatting limit had prevented 67 valid even-order random inputs from being scored. The release replay recovers all 67 with the published polynomial evaluator. Both minima are unchanged. The 405 odd-order proposals across the random and structured searches are outside the reflection assumption used to split the matrix. The second structured generator produced no configurations. Rows in the follow-up and selected-factor checks are labelled separately. [Configurations and terminal measurements](configurations.json.gz)

At the best point $d=10$, $H=430.19016$, $\log|Q(\zeta(7))|=315.58930$ and $m_2=-221.55286$. The gap before division by $d\log d$ is 264.03160 nats. For the 20 selected points, **each of the two positive-degree parity factors is irreducible**. The full determinant polynomial is their product. One of those 20 has positive $m_2$ (about 30.02) alongside a positive real gap. For the 112 quartic follow-up inputs, the best score at each even degree from 8 to 34 ranges from 18.62 to 25.48. The two endpoints of that range describe degreewise minima.

For $z=0$ the small positive integers no longer vanish under the fourth derivative. In the coordinate of the centered half-integer nodes the defining sum starts at $x=(n+1)/2$. Direct numerical summation at 80-digit precision for the best point gives block log determinants −40.9132065493 and −29.8822689140. Their sum agrees with $\log|Q|+\log|\mathrm{content}|=-70.7954754633$. Extending the sum down to 1 would change the result. [Direct sum](direct_sum.py)

Grade C numerical study. DeepSeek generated the structured input proposals. The computations use rational moments and polynomial determinants from the previous release. A separate implementation checked the best determinant by direct summation. The release replay tests every supported archived proposal, including the recovered random inputs, and checks the selected parity factors. No ChatGPT research review or Lean formalization covers the search. Run with Python 3.10+, python-flint, mpmath and SymPy.

```sh
python replay.py
python direct_sum.py
```
