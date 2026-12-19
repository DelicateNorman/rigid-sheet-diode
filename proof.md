# Can rigid sheets beat the steady diode limit?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal proposers. Research note for review, 19 December 2026 UTC.

## 1. An open problem from the literature

Sungwoo Kang [1, p. 4] asks whether the long-time Child-Langmuir bound holds for rigid charge sheets. Consider a one-dimensional planar vacuum diode, empty initially. Sheets enter at rest, are absorbed at the anode and feel the mean of the fields on their two faces. Measure distance in gap widths, time in the steady Child-Langmuir transit time at the maximum voltage, charge per area in the corresponding steady gap charge, and field in that charge unit divided by the permittivity. The classical limiting current is then **one**.

Let $0\le s_1<s_2<\cdots$ be locally finite launch times and $h_i>0$ the sheet charges, with no equality-of-size restriction. Write $Q(t)=\sum_{s_i\le t}h_i$. For each sheet let $x_i(s_i)=\dot x_i(s_i)=0$. For measurable $0\le V(t)\le 3/4$ (voltage in field units times the gap), set
$$
 F(t)=V(t)-\sum_{s_i\le t} h_i(1-x_i(t))_+,\qquad
 \ddot x_i=6\left(F(t)+\sum_{j>i:\ s_j\le t}h_j+\tfrac12h_i\right).
$$
Here $(z)_+=\max(z,0)$. Integrate the acceleration from launch, continuing positions beyond one only for bookkeeping. Require $F(t)\ge0$ at all times, including right after every launch. This is the nonreversing cathode condition in the convention of force toward the anode.

**Must every admissible train satisfy**
$$
 \limsup_{t\to\infty}\frac{Q(t)}{t}\le1\ ?
$$
A disproof needs a sustained excess; a single short pulse above the steady rate is insufficient.

Reference [1] distinguishes this long-time question from its stronger finite-time theorem. We use discrete, separately launched sheets, allowing an arbitrary sequence of charges. This spells out the model in the question, not an assertion that [1] prescribes every detail of the launch convention. The simultaneous-launch limit is discussed in §4.

\newpage

## 2. Results for review

* We obtain the conjectured bound for **equal sheets** at arbitrary times and for all trains in which every charge is at least 97% of the largest (supremum). We also get it whenever all charges are at least $0.46$ in these units, or when the charges tend to zero. In particular, any possible violation requires dispersion in sheet sizes.
* For unrestricted charges we obtain $1.177031$ in place of one, with an explicit finite-time estimate. We construct equal-sheet trains with rates arbitrarily close to one. Thus the best possible bound is at least one.
* The full question is equivalent to a **finite** test. A counterexample exists if and only if there is a finite rational block at constant maximum voltage with strictly positive cathode field after every launch and $Q(t)>t+3/2$ at the last launch. We give a one-sided rational verifier complete under refinement for such blocks.
* The last two sections on the continuous fluid address two related questions of [1]. They give the optimal transient constant for that model and convergence in charge, fields and currents as specified there. They do not assume a rigid sheet can be replaced by a fluid sheet of the same charge.

![Rigid trajectories and the residual in the current comparison](sheets.png){width=99%}

In the left panel the second launch is delayed until the cathode field can support it. The right panel tests a comparison inequality. Its failure is a limitation of that proof, not a violation of the current bound.

\newpage

## 3. Which current and which sheet?

Let $D$ be the gap, $V_*$ the maximum voltage, $\varepsilon_0$ the permittivity and $e,m$ the magnitude of the electronic charge and the electron mass. The steady cold limit and units are
$$
 J_*=\frac49\varepsilon_0\sqrt{2e/m}\,V_*^{3/2}/D^2,\quad
 T_*=\frac{3D}{\sqrt{2eV_*/m}},\quad Q_*=J_*T_*=\frac{4\varepsilon_0 V_*}{3D}.
$$
The dimensionless voltage cap is $U=V_*\varepsilon_0/(DQ_*)=3/4$; the acceleration coefficient is $e Q_* T_*^2/(m\varepsilon_0 D)=6$. These differ from the units of [1], not from its maximum-voltage convention. Integrating the field across the unit gap gives the cathode field $F$ in §1. Each sheet behind a given sheet contributes a full jump to the latter's local field and the sheet itself contributes half.

Put $a_i=\sum_{j\le i}h_j$, $a_0=0$, $m_i=a_i-h_i/2$, and
$$
 G=F+Q=V+\sum_{s_i\le t}h_i\min(x_i,1).
$$
The equation of motion reads $\ddot x_i=6(G-m_i)$. For a prescribed finite prefix of launches these equations have a unique solution by the global Lipschitz bound on the truncated positions, solving successively between launches. For measurable voltage we mean twice integrated equations. Local finiteness suffices on every bounded time interval.

If $F\ge0$, each acceleration after entry is at least $3h_i$, and $h_i\le U$ by testing the field immediately after entry. For $i<j$, the acceleration difference after the later launch is $6(m_j-m_i)>0$. The earlier sheet has already made nonnegative progress in both position and velocity. Thus sheets cannot overtake, and continuing a sheet on paper after $x_i=1$ is harmless. It contributes nothing to $U-F$ at maximum voltage, and is never behind a still traveling sheet.

A charge interval in the **fluid** of [1] does not move this way. Its labels have individually different accelerations. Their mean agrees with the rigid acceleration for a given $G$, but taking the mean before capping positions at one can change how much space charge is left at the cathode. This is why the fluid comparison cannot just be applied to concentrated emission times.

\newpage

## 4. Two reductions

**Maximum voltage suffices.** For a fixed list of launches replace $V$ by $U$. Then $G$, positions and speeds can only increase. Indeed the equation for $G$ is order preserving in $V$ and in past values of $G$ by the integrated trajectory formula. On $[0,T]$ the positive part of a violation of the comparison is bounded by
$$
 6Q(T)\int_0^t(t-u)(G_1-G_2)_+(u)\,du,
$$
where $V_1\le V_2$. Iteration gives a factorial denominator $(2r)!$ after $r$ steps and forces the violation to vanish. Thus $F=G-Q$ stays nonnegative. At constant voltage $G$ is continuous and nondecreasing along admissible histories, and the field need only be checked at launches: between them nonnegative velocities and positive accelerations persist by continuation.

**Intervals can start afresh.** At an arbitrary cut, discard all earlier sheets, shift the origin and subtract their full charge from the cumulative labels. The retained sheets originally saw the effective voltage
$$
 V_{\rm eff}=V-\sum_{\rm old}h_i(1-x_i)_+
$$
in the reduced problem. This is nonnegative by admissibility and at most $U$. Hence starting the retained block from an empty diode at $U$ preserves feasibility. The estimates below on $Q(t)$ therefore also apply to charge launched in any interval of length $t$.

We may use finite lists, and even allow simultaneous launches with a specified front-to-back order, giving them separate midpoint labels. The field test after a group also implies the tests after each partial group. Later we show how to separate the times strictly for any strict block certificate. Coalescing a group into one larger rigid sheet would be a different dynamics.

**Earliest times for a given charge list.** At $U$ launch sheet $i$ at the first instant $G\ge a_i$ after the preceding launch. This is possible since earlier sheets eventually leave. This rule minimizes every launch time for that fixed list if ties are allowed. For a proof, suppose the first $i-1$ launches occur no later than in a competing schedule. For each such sheet, when its counterpart starts, the earlier one already has nonnegative position and speed. The same integral comparison as above bounds the competing $G$ by the earlier train's $G$ for these two prefixes: extra terms prior to a counterpart's entry are nonnegative. At the competitor's next launch its prefix already has $G\ge a_i$ and the earlier prefix does too. Induct starting with the first launch.

\newpage

## 5. A line test for the cumulative field

Fix a finite list and $c>0$. Let $R=c^{2/3}$ and define
$$
 \phi_h(u)=u_+^3+\tfrac32h u_+^2,\qquad
 L_c(y)=y-\sum_i h_i\min\left(1,\frac{\phi_{h_i}(y-a_i)}{c^2}\right).
$$
We use this as a sufficient test:
$$
 L_c(y)\ge U\ \text{for all }y\ge R,\quad R>U
 \quad\Longrightarrow\quad Q(t)\le G(t)\le R+ct
$$
at maximum voltage on that list. A finite train may be stopped after the last launch and continued without further emission.

To see this, increase the slope to $c'>c$ while keeping the intercept $R$. Wherever the original test has equality, some term is positive and unsaturated or exactly at saturation. In fact if every positive term is strictly saturated, $L_c$ has derivative one there (also at $y=a_i$ for any term just turning on). Such a point cannot minimize $L_c$ in the interior. At $R$, no term has saturated: $\phi_h(R-h)<R^3$ for $h>0$. With no positive terms $L_c(R)=R>U$. Thus $L_{c'}(y)>U$ for every $y\ge R$.

Suppose $G$ first meets $B(t)=R+c't$ at time $t$. For each launched sheet, $G(s_i)\ge a_i$ by the field test. Necessarily $s_i\ge(a_i-R)/c'$. Up to contact its continued trajectory satisfies
$$
 \begin{aligned}
 x_i(t)&\le6\int_{(a_i-R)/c'}^t (t-u)(B(u)-m_i)\,du\\
       &=\frac{\phi_{h_i}(B(t)-a_i)}{(c')^2}.
 \end{aligned}
$$
The new lower integration limit can be negative; the added part of the linear integrand is nonnegative. Substitute into $G=U+\sum h_i\min(x_i,1)$, also including any nonnegative terms for as yet unlaunched sheets. This contradicts $L_{c'}(B(t))>U$. Let $c'\downarrow c$. By truncating to the launches through any specified time, uniform tests for finite lists give bounds for locally finite trains.

\newpage

## 6. Exact accounting at a clipping point

Write $b_c(h)>0$ for the unique positive root of
$$
 b^3+\tfrac32 h b^2=c^2 .
$$
It lies strictly between $R-h$ and $R$. Therefore the thresholds $y_i=a_i+b_c(h_i)$ belong to the disjoint intervals $(a_{i-1}+R,a_i+R)$ and are strictly ordered. Between thresholds $L_c$ is concave: each summand being subtracted is either constant or convex, including at its turn-on. After the last threshold $L_c$ increases. It suffices to check $R$ and each $y_i$.

At $y=y_i$ put $D=y-a_i=b_c(h_i)$ and remove the fully capped terms through $i$. At $y=R$ remove none and put $D=R$. Of the subsequent terms take those with $a_j\le y$, and write $u_j=y-a_j$. Their intervals $[u_j,u_j+h_j]$ fill $[r,D]$ in reverse order for some $r\in[0,D]$, possibly $r=D$ if there are none. With no restriction on the sizes,
$$
 \begin{aligned}
 \int_u^{u+h} z^3\,dz-h\phi_h(u)&=h^3(u+h/4),\qquad u\ge0,\\
 L_c(y)&=D-\frac{D^4}{4c^2}+\frac{A}{c^2},\\
 A&=\frac{r^4}{4}+\sum_j h_j^3(u_j+h_j/4).
 \end{aligned}
$$
The sum in $A$ is over just those subsequent terms. This is a positive correction, not an error estimate in absolute value.

For $c=1$, ignoring $A$ leaves the deficit
$$
 U-D+D^4/4=\tfrac14(1-D)^2(D^2+2D+3).
$$
It is zero at $D=1$ but positive at a threshold. The discrete correction must compensate the deficit for the test to succeed. This distinction between a threshold and a complete interval of charge is precisely where the fluid proof needs modification.

\newpage

## 7. A bound for unrestricted trains

Let $0<H\le U$ bound all sheet charges. Use
$$
 b=\frac{1-2H+\sqrt{1+2H+4H^2}}{2},\qquad
 c=b\sqrt{b+\tfrac32 H}.
$$
Then $b=b_c(H)$ and
$$
 b-\frac{b^4}{4c^2}=U
$$
by $b^2+(2H-1)b-\tfrac32H=0$. We have $b>U$ by testing the quadratic there, so $R>b>U$. For every point to be checked in §6, $b\le D\le R$. On this interval $D-D^4/(4c^2)$ is nondecreasing. Dropping $A$ thus proves
$$
 Q(t)\le c^{2/3}+ct .
$$
In particular $c\ge1$ because the maximum at $R$ is $3R/4\ge U$. At $H=3/4$ one obtains
$$
 b=(\sqrt{19}-1)/4,\qquad c=1.1770307336\ldots .
$$
If $h_i\to0$, remove any finite initial segment and apply the bound to a tail with arbitrarily small $H$. Since $c\to1$ as $H\downarrow0$ and the discarded charge is fixed when taking the long-time limit, this proves the requested bound for such trains.

**Why the slope in this argument cannot just be set to one.** Start with $h_1=3/4$ followed by sheets of charge $1/100$. At $y_1=3/4+b_1(3/4)$, one has $0.73<D<0.74$ by cubing in the threshold equation. With 110 following sheets $r<0.01$. The sum in $A$ is bounded by $10^{-4}D^2/2$, using $u+h/4\le u+h/2$. Thus $L_1(y_1)<0.67$. The trial field fails the test, quite apart from whether a trajectory can reach it.

More generally, following a fixed first charge $H$ by sufficiently many equal charges tending to zero makes $A$ tend to zero there. This shows why taking the sharp worst case of the line test alone does not answer the question.

\newpage

## 8. Small sheets of comparable charge

Suppose $H\le12/25$ and all charges lie in $[0.97 H,H]$. Set $c=1$. At $D=1$ we are done. At a threshold let $h$ be the size of the sheet just clipped, so
$$
 h=\frac{2(1-D^3)}{3D^2},\qquad a=\tfrac{97}{100}h .
$$
All subsequent sizes $v$ are at least $a$. For every $u\ge0$,
$$
 v^3(u+v/4)\ge a^2 v(u+v/2-a/4).
$$
Indeed the coefficient of $u$ is adequate and $(v/a)^3\ge2(v/a)-1$ for $v/a\ge1$. Summing via the partition of §6 gives
$$
 \begin{aligned}
 A&\ge r^4/4+a^2(D^2-r^2)/2-a^3(D-r)/4\\
  &\ge a^2D^2/2-a^3D/4-a^4/32.
 \end{aligned}
$$
The latter inequality uses $p(t)=t^4-2t^2+t+1/8\ge0$ for $t=r/a\ge0$. For $t\ge1$ this follows from $(t^2-1)^2+t-7/8$. On $[0,1]$, for each $j=0,1,2,3$ the coefficients of
$$
 (1+w)^4p\left(\frac{j+(j+1)w}{4(1+w)}\right)
$$
are positive (minimum $17/256$). Take $w\ge0$ and include endpoints by continuity.

It remains to show that the last lower bound for $A$ dominates the deficit in §6. The formula for $h$ is decreasing in $D$ and gives more than $12/25$ at $D=161/200$, so $D>161/200$. The polynomial
$$
 \frac{D^8}{(1-D)^2}\left[\frac{a^2D^2}{2}-\frac{a^3D}{4}
 -\frac{a^4}{32}-\frac{(1-D)^2(D^2+2D+3)}4\right]
$$
after substitution has degree ten in $D-161/200$ and every coefficient exceeds $1/1000$. These rational expansion checks are reproduced in **verify.py**. The deficit is covered, so $Q(t)\le t+1$.

\newpage

## 9. Large sheets: use the next launch

Suppose instead that every sheet has size at least $23/50=0.46$. Take successive sizes $a,b\in[23/50,U]$ and interlaunch time $\tau$. Until the second launch, the first of this pair has position $x$ at elapsed time $u$ satisfying
$$
 \ddot x\le6(U-a/2+ax),\qquad
 x(u)\le\frac{U-a/2}{a}\left(\cosh(\sqrt{6a}\,u)-1\right).
$$
Every earlier sheet contributes nonpositive space-charge correction to this bound. It remains valid on the continued trajectory after absorption, since $1-x\le0$ there. The field condition at the second launch requires $a x(\tau)\ge a+b-U$.

We claim $\tau>b$. It suffices to check
$$
 Z(a,b)=a/2+b-(U-a/2)\cosh(\sqrt{6a}\,b)>0 .
$$
This expression is concave in $b$, so the two endpoints suffice. It is increasing in $a$: with $z=\sqrt{6a}\,b$ the derivative is
$$
 (1+\cosh z)/2-(U-a/2)3b^2\,\sinh(z)/z.
$$
By the trapezoid bound for convex $\cosh$, $\sinh(z)/z\le(1+\cosh z)/2$, and $(U-a/2)3b^2\le0.52\cdot3(3/4)^2<1$. At $a=23/50$ both endpoint values of $Z$ exceed $1/1000$. For an exact check, upper bound the cosine hyperbolic by the terms through degree 12 and the degree 14 term divided by $1-z^2/(15\cdot16)$. This bounds the tail geometrically.

Summation gives $Q(t)\le U+t$. If the largest size bound $H=\sup_i h_i$ exceeds $12/25$ and every sheet has at least $0.97H$, then every charge exceeds $0.4656$, so this case applies. Together with §8 this proves the 97% assertion for all size scales, without any timing assumption beyond admissibility.

\newpage

## 10. The value one is attainable as a supremum

There is no uniform strict gap below one for rigid sheets. Fix $0<h\le1/10$ and choose
$$
 c=(1-h^2)^{3/2},\quad R=1-h^2,\quad s_i=ih/c,\quad h_i=h.
$$
We show that this constant-spacing schedule is admissible at $V=U$. To do this, prescribe a comparison history $G(t)=ct$. It satisfies $G\ge Q$ and gives sheet trajectories
$$
 x_i(t)=\frac{\phi_h(ct-ih)}{c^2},\qquad t\ge s_i.
$$
The voltage it requires is $V(t)=L_c(ct)$ for the list of charges through $t$. It is nonnegative since $ct\ge Q(t)$ and each capped position is at most one.

Apply the accounting of §6 at an arbitrary $y=ct$, removing all fully clipped terms. Then $D\le R+h$: if the next term has turned on, its argument $D-h$ is at most $b_c(h)<R$; otherwise $D\le h$. The remainder $r$ is at most $h$. Thus
$$
 \begin{aligned}
 L_c(y)&\le 3R/4+\frac{h^2 D^2/2+h^4/4}{c^2}\\
 &\le 3R/4+h^2\frac{1.1^2/2+0.01/4}{0.99^3}<3/4 .
 \end{aligned}
$$
Here the quartic part is bounded by its global maximum over $D\ge0$; for the sum use $u+h/4\le u+h/2$. Increasing the voltage to $U$ preserves admissibility by §4. The launch rate is exactly $c$ in the limit $t\to\infty$, and $c\to1$ as $h\downarrow0$.

This is a lower construction for the supremum of long-run currents. It does not infer an infinite-time lower bound from a short computation, or use the continuous limit as if it were itself a train of rigid discrete sheets.

\newpage

## 11. A universal clearing time

Use maximum voltage. Stop launching at any time $t$. For $u>0$ write $M$ for the total charge still traveling at $t+u$. Every one of these survivors was present throughout the intervening time. In the acceleration of each survivor keep just its half jump and the full jumps of surviving sheets behind it. All other terms are nonnegative. Starting positions and velocities are nonnegative, so the charge-weighted sum of survivor positions at $t+u$ is at least
$$
 3u^2\left(\sum_i h_i^2/2+\sum_{i<j}h_i h_j\right)
 =\tfrac32 u^2 M^2.
$$
Both sums here are over survivors only. Consequently
$$
 U-F(t+u)\le M-\tfrac32u^2 M^2\le\frac1{6u^2}.
$$
Any sheet surviving up to $t+3/2$ would therefore travel at least
$$
 \int_{1/2}^{3/2}(3/2-u)\left(\tfrac92-\frac1{u^2}\right)\,du
 =\tfrac14+\log3>1
$$
in the final unit of time alone. Thus the diode can always be emptied in less than $3/2$ more units. The possibly unbounded number of sheets over a long interval does not appear in the estimate.

**Reduction to a finite excess.** A violation of the limsup bound gives a finite prefix with $Q(t)-t>3/2$. Take $t$ to be the last launch of that prefix, by moving it earlier if necessary. Replace the voltage by $U$. Conversely, if such a prefix exists, stop, wait $3/2$ and repeat the identical block at period $t+3/2$. The gap empties between blocks, and charge per period exceeds the period. This also means that if the answer to §1 is yes, the same bound with additive constant $3/2$ holds on every finite interval by §4.

The use of injected charge is immaterial for the limiting ratio: at any time, the total charge still present from at least one unit of time earlier is at most $2/3$, by the same surviving-pair estimate ($M\ge\tfrac32 M^2$). The last unit contributes at most $c+c^{2/3}$ by §§4 and 7 at $H=U$. Hence the total emitted and collected charges differ by a bounded amount. Also $G-Q=F$ is bounded.

\newpage

## 12. Rational counterexample certificates

Suppose a finite block passes the strict excess test, but has zero field at some launches. Replace every charge by $\lambda h_i$, every time by $s_i/\sqrt{\lambda}$, and the constant voltage $U$ by $\lambda U$, for $0<\lambda<1$. The same positions at the rescaled times solve the equations, with field multiplied by $\lambda$. Take $\lambda$ near one to keep the excess strictly above $3/2$. Raising voltage back to $U$ increases the field by at least $(1-\lambda)U$ at all times by the position comparison. The inequalities at every launch are now strict.

At fixed finite list length, the post-launch fields depend continuously on the ordered times and charges. Between launches use the Lipschitz system on all already launched sheets with positions capped only in the field. Dependence on the interval length is continuous too, including at zero. At injection append a sheet at rest, and subtract its charge from the cathode field. This proves continuity by finite composition, including through anode crossings. We can therefore separate any tied times in their given order and approximate by nonnegative rational times and positive rational charges while preserving the strict inequalities. This proves the equivalence stated in §2.

**Verifier.** For a block at $U$ one only needs rigorous lower bounds for positions at the launches. Between launches $G$ is nondecreasing. Use the field computed from the current lower positions to lower bound each acceleration. In a step of length $\delta$ update lower position and speed by
$$
 x_{\rm new}=x+v\delta+\tfrac12 a\delta^2,\qquad
 v_{\rm new}=v+a\delta,\qquad a=6(G_{\rm low}-m_i),
$$
rounding both down to multiples of $N^{-3}$ for $N$ equal subdivisions per interlaunch gap. Drop a sheet only once its lower position reaches one, keeping its full label charge in $Q$. Check **positive** lower field after every injection. If this cannot be certified, the result is inconclusive. Even a strictly feasible block must pass the separate rational excess test.

Induction gives valid lower bounds as long as these tests pass. For completeness, retain continued coordinates in the error analysis, freezing their field contribution at one after the lower crossing; dropping them has the same effect. On the fixed finite time span the Lipschitz right side gives a one-step error bound $(1+C\delta)e+C'(\delta^2+N^{-3})$, with constants allowed to depend on the block. Summing over the fixed number of gaps gives $O(1/N)$ error. Equivalently run without the early rejection for this estimate and then use the strict launch margins to see that no rejection occurs for large $N$. Thus strict certificates are eventually recognized.

\newpage

## 13. Independent checks of the rigid dynamics

**Between events.** Let $H$ be the total active charge, $x,v$ the vectors of active positions and speeds and $h$ their charges. Compute $m_i$ counting only the active list. Between events at voltage $U$, set
$$
 B=U+h\cdot x-H/2,\qquad P=h\cdot v,\qquad \omega=\sqrt{6H}.
$$
Since $\sum h_i m_i=H^2/2$, the time evolution of $B$ is $B''=6HB$ with initial derivative $P$. At elapsed time $s$ the position of sheet $i$ is
$$
 x_i+s v_i+3s^2(H/2-m_i)
 +\frac{B(\cosh(\omega s)-1)+P(\sinh(\omega s)/\omega-s)}{H}.
$$
For the next event take the first zero of the maximum of the front position minus one and the cathode field minus the next requested charge, handling immediately feasible launches first. For an empty gap launch immediately. This gives a floating-point implementation of the earliest-time rule. A second calculation integrates all the equations in §1 directly at the resulting prescribed times.

**Checks.** The event calculation and direct integrations agree on the launch fields to within $5\cdot10^{-10}$ for four test trains of 4, 7, 16 and 34 sheets. In 180 trials with repeated lists of two to six different sizes the largest ratio of charge in the second half to its elapsed time was about 0.99742. This is not a rigorous rate bound. For $h=U$ only one sheet travels at a time in the earliest train, and its transit time is $\operatorname{arcosh}(3)/\sqrt{6U}$, giving an independent late ratio of about 0.90256, in accord with Eq. (9) of [1] in rescaled units.

The three launches in the left panel on page 2 have times $(0,7/10,7/5)$ and charges $(2/3,1/2,1/3)$. The rational test certifies a post-launch field of at least $64581/1048576$ at all three. At second launch time $3/5$ instead of $7/10$ the field would be negative, consistent with the one-sheet formula in §9. The right panel evaluates $[L_1(y_1)-U]/h^2$ at the first clipping threshold for first charge $h$ followed by sufficiently many sheets of charge $h$ or $h/10$. Neither panel is an excess certificate.

\newpage

## 14. Separate fluid result: the optimal transient constant

For comparison we address Eq. (7) and the last question in [1]. Only in §§14–16, $Q$ denotes the **fluid** space-charge-limited charge history of Theorem 2 of [1], from an empty gap at constant maximum voltage. Each individual charge label $q$ accelerates according to its own label. In our units $G=Q$, and [1, Eqs. (3), (6)] give
$$
 X_B(q,t)=6\int_0^t(t-u)(B(u)-q)_+\,du,\qquad
 \Psi[B](t)=U+\int_0^\infty\min(1,X_B(q,t))\,dq,\qquad Q=\Psi[Q].
$$
The solution is nondecreasing, continuous on $[0,\infty)$ with $Q(0)=U$ (an initial jump from the empty state). It is in fact strictly increasing: over any nonempty positive time interval some uncapped labels have already acquired positive speed, for example labels just below $Q(t)$ at a positive left endpoint $t$. For the latter assertion use continuity, $X_Q(q,t)\le 3t^2(Q(t)-q)_+$, and a positive subinterval of earlier times with $Q(u)>q$. At zero, the initial sheet starts moving immediately.

The map preserves order, and subsolutions lie below supersolutions, by [1, Lemma 1] or by integrating the positive-part difference over a bounded label range on each compact time interval and iterating as in §4. The functions $B=t$ and $B=t+U$ bracket $Q$. For the lower one the image is $U+t^4/4\ge t$ up to time one, then exactly $t$.

For $B=t+U$, the initial labels $q=U-v$, $0\le v\le U$, have $X_B=t^3+3vt^2$. Later labels of age $s$ have $X_B=s^3$. For $t\ge1$ the image equals $B$. For $1/4\le t<1$ it suffices to check
$$
 \int_0^U(1-t^3-3vt^2)_+\,dv\ \ge\ \int_0^{1-t}(1-(t+v)^3)\,dv.
$$
Indeed this says the initial labels contribute at least the steady missing charge after accounting for the later labels. It follows from $1-t\le U$ and $(t+v)^3\ge t^3+3vt^2$. For $0\le t\le1/4$ the image minus $U$ is at most $Ut^3+3U^2t^2/2+t^4/4\le t$.

Thus $t\le Q(t)\le t+U$. Equality in the upper bound at zero proves $c_*=U$ in our units, i.e. $\varepsilon_0 V_*/D$ physically, by the maximality in [1, Theorem 2].

\newpage

## 15. The fluid charge approaches a fixed offset

Write $p(t)=Q(t)-t\in[0,U]$. For $t\ge2$ all labels $q\le t-1$ are capped because $Q(u)\ge u$. For $q\ge t-1$, times $u\le t-2$ give no contribution since $Q(u)\le u+U<t-1$. Substitution $q=t+z$ gives an autonomous finite-memory rule
$$
 \begin{aligned}
 p(t)&=U-1+\int_{-1}^{U}\min(1,Y_t(z))\,dz,\\
 Y_t(z)&=6\int_0^2 r\,(p(t-r)-r-z)_+\,dr.
 \end{aligned}
$$
Every constant $b\in[0,U]$ is fixed: $Y=(b-z)_+^3$ and the integral is $b+1/4$. The rule is monotone and Lipschitz in the recent values in the uniform norm. Bounds by constants on a full two-unit history persist. To justify this despite dependence on arbitrarily recent times, the positive part of a violation after the history is bounded by $6(1+U)$ times the convolution of $r$ with the previous violation on $0\le r\le2$. Iterating on a finite interval gives zero.

Hence the maximum on $[t-2,t]$ decreases weakly and the minimum increases weakly. Call their limits $M,m$. Translates of $p$ out to infinity are locally equicontinuous. For example $Q$ is Lipschitz there: in differentiating $\Psi[Q]$, a label below $t-1$ remains capped, and over a time increment at most one only labels through $t+1+U$ matter. For $q\ge t-1$ the derivative $6\int_0^s(Q(u)-q)_+\,du$ of $X_Q(q,s)$ on $t\le s\le t+1$ is uniformly bounded since the active time span and the integrand are both bounded by $2+U$.

Take a locally uniform subsequential limit of translates centered at times tending to infinity where $p$ tends to $M$. Such times exist by the moving maximum. The entire limit $P$ satisfies the same rule, $P(0)=M$, and every two-unit window has maximum $M$ and minimum $m$. Equality at zero forces $P(-r)=M$ for every $0<r<1$: if it were smaller near some $r_0$ there, compare with the constant $M$ for $M-1<z<M-r_0$. On a positive measure set of such $z$ the integral strictly decreases and was already below one before clipping. This contradicts equality.

Repeat at earlier points of maximum. The entire past is constant, so $m=M$. Therefore $Q(t)=t+p_\infty+o(1)$ for a fixed $p_\infty$. No numerical value for it is assumed.

\newpage

## 16. In what sense the fluid becomes steady

For $q=Q(t)-w$, $0\le w\le 9/8$ and large $t$, the label was launched at the unique $s(q)>0$ with $Q(s(q))=q$. Uniformly on this range its age satisfies
$$
 t-s(q)=w+o(1),
$$
since $Q(u)=u+p_\infty+o(1)$, $s(q)\to\infty$ uniformly, and $w$ is bounded. The uncapped position and speed at time $t$ are therefore
$$
 X_Q(Q(t)-w,t)=w^3+o(1),\qquad
 \partial_t X_Q(Q(t)-w,t)=3w^2+o(1),
$$
where the time derivative is taken at fixed label before evaluation. These follow by integration over the bounded age, uniformly, replacing $(Q(t-r)-Q(t)+w)_+$ by $(w-r)_+$.

The position is strictly increasing in $w$ for $w>0$, and the unique exit coordinate $w_e$ at which it equals one tends to one. Uniform inversion gives $w(x,t)\to x^{1/3}$ uniformly for $0\le x\le1$. The gap field in our force convention is precisely $w(x,t)$, the charge behind the observed point, and the velocity tends uniformly to $3x^{2/3}$. For $x>0$ the derivative of position with respect to $w$ is $3(t-s(q))^2$ by differentiating the positive-part integral (there is only one equality time). Thus the density tends to $1/(3x^{2/3})$ and the transported current tends to one, locally uniformly away from the cathode. No finite density is asserted at zero.

Finally differentiate the capped representation for $Q$ at large $t$. Only the unique exit label is at the cap boundary, a null set, and on a compact neighborhood of $t$ the derivatives are bounded on a finite relevant label interval. Dominated convergence gives
$$
 Q'(t)=\int_0^{w_e}\partial_t X_Q(Q(t)-w,t)\,dw\ \longrightarrow\
 \int_0^1 3w^2\,dw=1.
$$
Thus even the instantaneous injection current converges in this fluid model. This conclusion is distinct from the comparison of long-time average currents for rigid sheets.

\newpage

## 17. Sources and scope

1. Sungwoo Kang, [Space-charge-limited emission bounds the time-averaged current of a planar diode](https://doi.org/10.5281/zenodo.24810603), 4 December 2026 preprint. [Versioned PDF, p. 4](https://zenodo.org/records/24810603/files/child_main.pdf#page=4). See the discussion following Eq. (9) and the closing list of open questions on pp. 4–5. This is the source of the question, including the distinction between rigid sheets moving under the average field and the noncrossing fluid. Theorems 1–2 and Lemma 1 concern the fluid. We use those results where indicated, not as the answer to §1.
2. M. E. Griswold, N. J. Fisch and J. S. Wurtele, [An upper bound to time-averaged space-charge limited diode currents](https://doi.org/10.1063/1.3503661) (2010) and [Amended conjecture on an upper bound to time-dependent space-charge limited current](https://doi.org/10.1063/1.3671961) (2012). The cathode condition matters when interpreting the discrete-particle comparison with [Zhu and Ang](https://doi.org/10.1063/1.3549868).
3. M. E. Griswold and N. J. Fisch, [Maximum time-dependent space-charge limited diode currents](https://doi.org/10.1063/1.4939607) (2016): comparison with the limit at the peak voltage, a different benchmark from averaging the static law over time.
4. Y. L. Liu, P. Zhang, S. H. Chen and L. K. Ang, [Maximal charge injection of consecutive electron pulses with uniform temporal pulse separation](https://doi.org/10.1063/1.4928586) (2015). The timing in §1 need not be periodic or uniformly spaced.

The remaining question after our bounds concerns arbitrary trains with unrestricted variation of the packet charges, each launched at rest. A single violating finite block as in §12 would suffice. No conclusions are drawn about a positive launch speed, a velocity distribution, transverse emission patches, or a field that may reverse at the cathode. In particular the time-periodic examples of [Caflisch and Rosin](https://arxiv.org/abs/1110.2840) use nonzero entry velocity.

See **log.md** for the literature search and limits on access. The proofs in §§5–12 and §§14–16 are given for review; the search for a counterexample is not exhaustive.
