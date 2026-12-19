# Random phases addressed by weak Ising fields

## Statement and conventions

Let \(n\) be the number of qubits, \(D=2^n\), \(H\) the normalized Walsh transform, and \(L=\lceil\log_2 n\rceil\). Write *negligible* for \(n^{-\omega(1)}\). We use forward, inverse, conjugate and transpose queries to the **same** sample. The argument also permits coherent selection among those queries and the identity. Work bits of a distinguisher or of a security reduction never belong to the implemented Hamiltonian.

**Theorem.** On precisely \(n\) data qubits, we obtain time \(k n^{o(1)}\) for information-theoretic security against \(k=n^{O(1)}\) queries, and \(n^{o(1)}\) for computational security against every polynomial-size quantum circuit. In either case the absolute difference in acceptance probabilities from the Haar experiment is negligible. Pair strengths are at most \(n^{-1/2}\) and total operator norm is \(O(n)\). The computational assertion uses subexponential post-quantum decision LWE at large modulus, with the quantitative parameters and short-input proof in §4. The strengthening to one polylogarithmic time bound covering the entire design range fails in general by §7.

Here \(n=N\). More precisely the design constructor takes a query **cap** \(\kappa\). Its time is \((\kappa+1)n^{o(1)}\), and the same distribution works for every \(0\le k\le\kappa\). Taking \(\kappa=k\) gives the order-specific bound. Taking \(\kappa=\lfloor n^{\delta/2}\rfloor\) gives one distribution per \(n\) for fixed \(\delta>0\), with time at most \(n^\delta\) for all sufficiently large \(n\). We quantify both choices below.

Our ideal ensemble is
\[
             U=B_2^\dagger F_4 H F_3 H F_2 B_1 .
\]
Here \(H_{a,b}=D^{-1/2}(-1)^{a\cdot b}\), the dot product is over the binary field, and each \(F_j\) is diagonal with entries equal to the product of the phases in §2, completed on all inputs in §5. The independent boundaries spread two copies of a query in the sense quantified below. Each diagonal core layer uses a new independent set of functions. We will compare the full coherent record of signed queries on a subspace selected in the proof.

The proof has two parts. First we compare the ideal ensemble to Haar without assuming any limit on the computation between queries. The comparison for random functions uses a fixed polynomial cap on queries but no cap on the number of possible inputs of a query in superposition. Sections 1–3 construct the comparison isometries. Then §§4–6 replace the functions and implement each sample. In particular the records below are mathematical registers in a purification of an ensemble, with no physical memory cost for the Hamiltonian. Throughout, the bits in an address carry both their ordinary binary labels for XOR and their Pauli eigenvalues for the pulses, with bit zero corresponding to eigenvalue one.

## 1. Two-copy boundary

Identify a matrix with its vectorization, normalized so that Pauli matrices give an orthonormal Bell basis. For one doubled register, the same-sign action is \(P\mapsto B P B^T\) and the mixed action is \(P\mapsto B P B^\dagger\). Put \(Q_a=\sum_x |x,x\oplus a\rangle\langle x,x\oplus a|\) and \(\Phi=|I\rangle\langle I|\) in normalized vectorization. For either action the diagonal membership test for \(Q_a\) on the Pauli basis asks whether the pattern of letters X and Y is \(a\).

Split the qubits into three fixed chunks \(X,Y,Z\) of sizes differing by at most one. Take \(\rho\le10^{-6}\) a sufficiently small positive constant. We require the following estimates on averaged pullbacks, in operator norm.

* For every \(a\), the same-sign pullback of \(Q_a\) is negligible. For the mixed action subtract \(\mathbf1_{a=0}\Phi\) before the pullback.
* The same estimates apply to the sum of the tests over all \(a\) of Hamming weight at most \(100\rho n\) on any one specified chunk, with the same subtraction once for mixed signs.

The conjugate actions satisfy identical estimates. To realize them, first apply independent random Pauli gates, then \(L^4\) rounds each consisting of independent uniform single-qubit Clifford gates and a pulse
\[
              \exp(i\theta\textstyle\sum_{u<v}s_{uv}Z_uZ_v),
       \qquad \theta=\lfloor\sqrt n\rfloor^{-1}/4 ,
\]
with independent fair signs. Finish by independent uniform single-qubit Cliffords. For every dense sign matrix used here or below, check its spectral norm is at most \(C_0\sqrt n\), with \(C_0=32\), and replace a failing pulse by the identity. This changes the distribution with exponentially small probability. Indeed a fixed pair of unit real vectors has a subgaussian bilinear form with variance proxy at most 2, so a union bound over two quarter-nets of size at most \(9^n\) gives failure probability at most \(2\cdot 9^{2n}\exp(-C_0^2 n/16)\le e^{-n}\), also for rectangular matrices. Indeed the largest net bilinear form is at least half the operator norm. The spectral test is implementable by exact positive-semidefinite testing on an integer Gram matrix with an integer bound. The diagonal energies are bounded by the spectral norm times \(n\theta\), hence by \(O(n)\), and the pulse lasts constant time.

The initial Pauli gates kill off-diagonal terms in the Bell basis by orthogonality of conjugation characters, since the transpose of a Pauli equals itself up to sign. Independent pulse signs make each edge toggle Z at both ends with probability \(p=\sin^2(2\theta)=\Theta(1/n)\) when the generator acts nontrivially. This occurs for unequal X-pattern bits in the mixed case and equal X-pattern bits in the same-sign case, by commuting the generator past the Pauli. All tests use the pre-pulse pattern since toggling Z leaves that pattern unchanged. Mixtures of Bell projectors thus stay mixtures.

For example, on a generator \(R=Z_uZ_v\) with \(PR=\zeta RP\), the action on the Pauli label is multiplication on the left by \(\exp(i s_{uv}\theta(1\pm\zeta)R)\), using plus for like signs. Averaging its projector over the sign removes the cross term. On a single site the identity \(U Y U^T=(\det U)Y\) turns the same-sign Clifford action into ordinary conjugation on \(PY\), followed by multiplication by \(Y\) and a scalar. This explains both transition rules used next. We analyze the independent signs before the spectral cutoff. The probability of changing a pulse bounds the change of each averaged projector in norm.

For mixed signs each Clifford randomizes nonidentity letters uniformly. Given support size \(s>0\), the number \(r\) of X-pattern bits is binomial with parameters \((s,2/3)\). With probability at least an absolute constant, \(r\ge s/3\). Each previously empty site then becomes occupied independently with probability \((1-(1-2p)^r)/2\ge c r/n\), for some absolute \(c>0\). Previously occupied sites can be lost only if their X-pattern bit is zero and they see an odd number of toggles. The expected number lost is at most \(s r p\). For \(s\le c_1 n\), with \(c_1>0\) sufficiently small, a binomial lower-tail bound and Markov's inequality therefore give a constant chance of growth by a fixed factor, and more precisely there are constants \(c_2,c_3>0\) such that the chance of failure to grow by \(1+c_2\) is at most \(\exp(-c_3s)\). For large \(s\) this follows from Chernoff bounds on \(r\), on the independent new occupancies and on independent losses conditional on the pattern (the edge sets to the active sites are disjoint). For bounded \(s\) it follows by shrinking \(c_3\) using the fixed positive chance, since choosing no incident edge among at most \(s^2\) possible loss edges has probability bounded below. Thus conditional on any start there is a constant probability of reaching \(c_1 n\) in \(O(\log n)\) consecutive growth rounds, by the positive infinite product of the success bounds evaluated at geometrically increasing sizes.

Once at \(s\ge c_1 n\), it stays there except with exponentially small probability per round. For \(s\in[c_1 n,3c_1 n]\) use the same growth estimate, choosing \(c_1\) three times smaller if necessary. At larger sizes \(r\ge s/3\) except with exponentially small probability and the active sites remain occupied. Above the threshold there is in fact positive linear support on every chunk after one more round, since either the chunk already contains linearly many active sites, or it has linearly many inactive sites each independently toggled with probability bounded away from zero and at most one half. Partition into \(\Theta(L^3)\) successive trials. After the last Clifford every nonempty letter has independent X-pattern probability \(2/3\), giving both asserted bounds. The identity is fixed.

For same signs a Clifford fixes the antisymmetric letter Y up to phase and uniformly permutes the other three possibilities. Before the pulse at least \(n/4\) sites have an active X-pattern except with exponentially small probability. Either a chunk already has many symmetric sites, or it contains many Y sites. More directly, any chunk with many inactive sites retains them all as symmetric. If it has many active sites, select half of its active sites, condition on all edges except those joining the selected sites to the remaining active sites, and obtain independent toggles with both outcomes bounded below. Thus there are linearly many symmetric letters per chunk except with exponentially small probability. The final Clifford gives an independent X-pattern probability \(1/3\) there, while remaining Y sites have X-pattern one. For both cases choose \(\rho\) below the smaller final Chernoff threshold divided by 100. We use this smaller positive constant throughout.

## 2. A diagonal phase layer

We identify computational bits with signs \(x_i\in\{1,-1\}\). There are two views. Controls are \(X\cup Y\) with targets in \(Z\), or controls \(X\cup Z\) with targets in \(Y\). In each view repeat each target once per batch, for \(L^4\) batches. Denote the number of rows in that view by \(R\asymp n L^4\). Rows are independent. A row with target \(j\) uses \(m=L^2\) hash angles and one independent modulation angle \(\eta\), each of the form
\[
        \theta(x)=u+\alpha\sum_{i\ \mathrm{control}}s_i x_i,
        \qquad \alpha=1/(16\lceil\sqrt n\rceil).
\]
Signs are independent and uniform. The independent offset \(u\) is uniform on a grid of \(2^{L^2}\) points round the circle. A hash bit is the sign of \(\cos\theta\), with ties fixed arbitrarily. A row is flat at \(x\) if every hash angle satisfies \(|\cos\theta|\ge 3w\), for \(w=L^{-8}\).

We call the angle parameters public data in the analysis. Only the resulting unitary is available to the adversary. On each row take three independent random Boolean functions of the hash, denoted by \(b_0,b_1,b_2\). On a flat input the row phase is
\[
 \exp\left(i\beta x_j\left[b_0 + b_1(1+\cos\eta)/2 + b_2(1+\sin\eta)/2\right]\right),
                 \qquad \beta=1/4.
\]
The convention off the flat set will be supplied in §5. We only require a diagonal phase of unit modulus depending on the functions through these same three bits at the one hash address, with arbitrary row-dependent public data. Different rows multiply. The averaged overlaps in this section concern independent random functions, or functions with enough exact independence to cover the queried addresses.

### 2.1 Good signed sets

A signed set has at most \(k\) locations, each occurring once with a sign \(\pm1\). Require that every pair have Hamming distance exceeding \(100\rho n\) in **each** chunk. For a small absolute \(\gamma>0\) chosen below impose two further requirements for each view.

1. Within the set the hashes of distinct locations differ on every row (as entire \(m\)-bit strings).
2. For every address \(z\), on at most \(\gamma R\) rows does its hash coincide with that of **any** member differing from \(z\) on at least \(\rho n\) controls.

Also require the following two properties of the public data, or discard the whole experiment in estimates of exceptional probability.

3. Every address is flat on all but \(\gamma R\) rows.
4. For every pair of addresses at control distance \(h>0\), there are at least \(20\gamma R\) rows with
\[
     (\cos\eta(x)-\cos\eta(y))^2+(\sin\eta(x)-\sin\eta(y))^2
                                    \ge c h/n
\]
for a fixed \(c>0\).

For any fixed separated set all failures have negligible probability. To verify 4, a difference of angles is twice \(\alpha\) times a sum of \(h\) independent signs. Its magnitude is between \(\alpha\sqrt h\) and \(8\alpha\sqrt h\) with constant probability by the fourth-moment bound \(3h^2\), Paley–Zygmund and Chebyshev. On this event it is at most \(1/2\), proving the claim by a binomial bound and union over \(D^2\) pairs, choosing \(\gamma\) sufficiently small. The same estimate and the uniform offsets give a constant bit-disagreement probability when \(h\ge\rho n\). Hence a full hash agrees with probability at most \(\exp(-c_\rho m)\). This gives 1 by union bound, and 2 by applying a binomial tail for each fixed \(z\) with per-row probability at most \(k\exp(-c_\rho m)\), then union over \(D\) addresses. For 3 the failure per row at a fixed address is \(O(mw+m2^{-m})=o(1)\). Again use the independent rows and union over addresses. The bounds hold for every polynomial \(k\), without making the row counts depend on its degree.

### 2.2 Coherent comparison

For each good signed set \(A\) define
\[
    T|A\rangle=\prod_{x\in A} f(x)^{\sigma_A(x)}
\]
as a vector in the Hilbert space of complex functions on the function samples with inner product given by expectation, where \(f(x)\) is the phase of the whole layer. Public data are held fixed. Let \(M_z\) multiply such vectors by \(f(z)\). On the good subspace
\[
  T^*T=I+E,\qquad T^*M_z^{\pm1}T=J_z^{\pm}+E_z^{\pm}.
\]
Here \(J_z^{\pm}\) adds the indicated signed occurrence at \(z\) with cancellation, then projects back to the good subspace. All errors are negligible **in operator norm**, uniformly in \(z\). We prove this by absolute row and column sums.

Consider the signed difference of sets \(A,-B\), optionally with one additional signed occurrence \(z\). Connect occurrences within distance \(\rho n\) on chunk \(X\). Each component contains at most one occurrence from each of \(A,B,\{z\}\). Indeed a shortest path witnessing a repeated type would have at most three edges, contradicting chunk separation. Thus each component is a singleton, a pair or a triple. Assign costs as follows.

* A singleton or triple costs \(n\).
* A pair with equal occurrence signs costs \(n\).
* A pair with opposite occurrence signs costs the full Hamming distance of the two addresses.

If the total cost is \(q\), the absolute overlap is bounded by \(\exp(-c' L^4 q)\) for a constant \(c'>0\).

For each component and each view remove rows where some member is nonflat or some member shares a hash with any occurrence outside the component. Membership of a common original set excludes such a collision by 1. For different original sets use 2, since different components are far on \(X\). For collisions with the extra \(z\) use property 2 of the original set with the candidate \(z\). Altogether we remove at most \(9\gamma R\) rows per component. The remaining Boolean function values for that component on those rows are independent of all other factors, including discarded ones from other components. The count is per component, so no union bound over the number of components is needed.

Each Boolean coefficient with signed total multiplier \(v\), \(|v|\le3\), contributes absolute average \(|\cos(\beta v/2)|\le\exp(-c_4 v^2)\). A component of odd size has a hash bucket with odd total multiplier for the constant coefficient. A pair in separate buckets also gives constant suppression. For a pair in one bucket either the two occurrence signs multiplied by their respective target signs agree, giving constant suppression, or they cancel and the two auxiliary coefficients give suppression by the squared chord difference in 4. In particular a pair at full distance \(h\) receives an exponent at least a constant times \(hL^4\), using the view with at least \(h/2\) differing controls and at least \(11\gamma R\) retained rows from 4. For equal occurrence signs and \(h\le n/20\), most rows have equal target signs, since each target appears equally often in its view. Such a pair therefore receives full linear cost as well. Multiplying independent factors proves the claim. The argument needs only \((2k+1)\)-wise independence per function.

Cost zero is exactly signed cancellation and then the overlap is one. To bound all other entries at fixed \(A,z\), take the fixed occurrences from \(A\) and the optional \(z\). Each nonzero-cost component contains a fixed occurrence or is a lone free occurrence from \(-B\). There are at most \(q\) nonzero components. List their types and participating fixed indices in canonical order. For each free occurrence in a positive-cost pair of distance cost \(h\), record its \(h\) flipped coordinates, and in a linear-cost component record its whole address. Record the free signs in positive-cost components only. Zero-cost signs are forced. Zero-cost pairs outside the list are then determined, except for the possible choice of pairing \(z\) with a fixed occurrence, which has at most \(k+1\) choices. This gives at most \((C n(k+1))^{Cq}\) possibilities at each integer \(q\ge1\) (the list can use explicit separators). This bound is symmetric between source and target. In either direction the sum of absolute errors is at most \(\sum_{q\ge1}[(C n(k+1))^C\exp(-c' L^4)]^q\), negligible at every fixed polynomial cap. If both row and column sums of absolute entries of a matrix are bounded by \(e\), its matrix element between unit vectors has magnitude at most \(e\), by bounding each \(|u_i v_j|\) by \((|u_i|^2+|v_j|^2)/2\). This proves the two norm bounds.

## 3. Recording argument

The recorders and three-table XOR encoding follow Schuster et al. (arXiv 2509.26310) and Gulati, Khurana and Tomer (arXiv 2610.03711, §§3–4 and Appendices A, B, H). We prove the needed estimates to specify the restrictions, normalization and query interface. All bounds allow unrestricted untouched reference spaces.

In §3 we give elementary error bounds for all sufficiently large \(n\) and
\(1\le k,\ k+1\le\exp(L^{5/4})\), a range containing each fixed polynomial cap eventually. The threshold in these estimates is independent of \(k\). Zero queries give identical experiments. We use the following bounds, allowing slack in the exponents to absorb the fixed constants of §§1–2.

* Each averaged test in §1 has norm at most \(b_n=e^{-L^2}\). Indeed the probability of missing the support threshold in the successive trials is at most \((1-c)^{c' L^3}\) for absolute \(c,c'>0\). Loss above threshold, final chunk failures, any prescribed pattern after the final Clifford and the spectral cutoffs contribute at most \(O((1+L^4)e^{-c''n})\) in total, after the indicated mixed subtraction.
* For one fixed separated set in one layer the probability of any failure in §2.1 is at most
  \[
     p_{k,n}=2nL^4(k+1)^2 e^{-L^{3/2}}+e^{-\sqrt n}.
  \]
  The first term covers test 1 in both views since \(c_\rho L^2\ge L^{3/2}\) eventually. In test 2 the row probability is then at most \(k e^{-L^{3/2}}\le\gamma/2\). Tests 3 and 4 also have constant slack in the row means by the choices there. The binomial tails summed over both views and at most \(D^2\) choices per test are \(O(D^2 e^{-c nL^4})\), covered by the second term.
* Both operator errors in §2.2 are at most
  \(\sigma_n=e^{-L^3}/(1-e^{-L^3})\), since \(C\log(Cn(k+1))-c'L^4\le-L^3\) in this range.

### 3.1 Two recorders

A record consists of a positive and a negative multiset of edges \((x,y)\) in forward input-output order, represented by the normalized equal superposition of their distinct orderings within each sign. Call a record bijective if all its input labels are distinct and all its output labels are distinct, across both signs. Each step changes size by at most one. Work on lengths through \(D\), using only the first \(k+O(1)\ll D\).

Define \(A_+\) on an input \(x\) and a record by adjoining \((x,y)\) positively and returning \(y\), in uniform normalized superposition over outputs unused in that record. Define \(A_-\) on an input \(y\) by adjoining \((x,y)\) negatively and returning \(x\), uniformly over unused inputs. Both maps are isometries up to size \(D-1\) and zero on the top size. Indeed the returned label uniquely identifies the newly adjoined edge. Let \(C_\pm\) restrict these maps to bijective records with the supplied query label also fresh on its side, and vanish elsewhere. Define
\[
  V=A_+(I-A_- A_-^\dagger)+(I-A_+ A_+^\dagger) A_-^\dagger,
  \qquad W=C_++C_-^\dagger .
\]
For conjugation exchange the two sign registers in these definitions. For inverse take the adjoint and for transpose take the adjoint of the exchanged version. Use the same registers for all four branches and identity on idle, with coherent selection by orthogonal control projections. Intervening adversary operations can be purified as isometries \(U_i\).

These are contractions. In \(V\) the two terms have orthogonal input and output supports. In \(W\) a fresh input is orthogonal to one paired to a negative edge and likewise on the output side. For each branch \(W^\dagger V=W^\dagger W\). Indeed \(C_+^\dagger A_+\) selects fresh bijective inputs and annihilates the range of \(A_-\), while \(C_+^\dagger(I-A_+ A_+^\dagger)=0\). Also \(C_- A_+=0\) since the returned output is already used, and \(C_- A_-^\dagger=C_- C_-^\dagger\). The corresponding calculation after exchanging input and output and the two signs gives the inverse case.

Let the boundaries be \(G\) on input and \(B^\dagger\) on output, with \(G,B\) independent copies from §1. Write \(V^b,W^b\) for the recorders with these boundaries, conjugating and reversing the entire sandwich as appropriate for each branch. Let \(Q\) rotate every positive edge by \(G\otimes\bar B\) and every negative edge by the conjugate. Then, even for fixed boundaries,
\[
            \|(V^b Q-Q V)\Pi_{\le k}\|\le \eta_{k,n}:=32(k+4)/\sqrt D,
\]
where \(\Pi_{\le k}\) is the length cutoff.

For a direct proof compare \(A_+\) with \(D^{-1/2}\sum_{x,y}|y\rangle\langle x|\otimes a^\dagger_{+,x,y}\), where creation adds a copy with coefficient \(\sqrt{1+\text{old multiplicity}}\). Use the analogous expression for \(A_-\). At size \(s\), if \(d\le s\) returned labels are used, the unused-label part has normalization error \(1-\sqrt{1-d/D}\le s/D\). For the used-label part, at a fixed output basis state the possible predecessor edges all share its returned label and the sum of their multiplicities is at most \(s+1\). Apply Cauchy–Schwarz with square-root weights and then sum over outputs. Each predecessor contributes at most \(s\) times, once per old label, giving squared norm at most \(s(s+1)/D\). Thus a creation or adjacent adjoint differs from its unrestricted formula by at most \(2(k+4)/\sqrt D\) on the required blocks through \(k+3\).

Creation is linear in the added vector and transforms by its single-edge rotation, as follows by symmetrizing a tensor with one extra slot. The unrestricted creation formulas therefore intertwine exactly. For instance \(B^\dagger A_+ G\) after this replacement and acting on the rotated memory creates the \(G\)-rotated input slot, and \(\sum_y B^\dagger|y\rangle|y\rangle=\sum_y|y\rangle\bar B|y\rangle\) supplies the rotated output slot. The analogous reverse formula uses \(G^\dagger A_- B\). Thus the boundary-dressed and \(Q\)-conjugated versions of each original factor differ by at most \(4(k+4)/\sqrt D\) via the unrestricted formula. Telescope between these two versions, so all surrounding factors are contractions. Adjacent boundary unitaries cancel, as do adjacent \(Q^\dagger Q\). The two linear and two cubic terms have eight factor occurrences in all, giving \(\eta_{k,n}\). The argument applies to each sign choice and to adjoints. Coherent controls take a maximum over branches.

### 3.2 Defect and overlap estimates

The forward defect
\[
       \Delta=\Pi_{\rm bij}-W^\dagger W
\]
on the query and record space is bounded above, on each length block below the top, by the sum of the following operators on ordered slots. For positive input slots take the projector \(E\) onto equality with the query. For negative input slots take \(E-\Phi\), with \(\Phi\) the normalized maximally entangled projector between that slot and the query. Analogous statements hold for the other branches by relabeling.

Here is a verification. Within bijective records, a fresh input has no defect. Equality with a positive input is entirely defective. In the remaining case the query equals the input of a unique negative edge. In the ordered embedding, split according to the position of that edge. At fixed position, fixed output of the marked edge and fixed remaining ordered edges, the admissible common inputs are precisely the labels absent from those remaining edges. The image of \(C_-\) is the uniform line on these inputs, with the other positions and their orderings symmetrized. More explicitly, a basis vector of the predecessor and its supplied output specifies the residual record and the marked output. Its image gives equal coefficients to all the possible marked positions, residual orderings and admissible inputs. For a symmetric vector, the coefficients at different positions and residual orderings already agree under relabeling, so projection onto this line is exactly averaging over admissible inputs at each position. The residual in that position has zero sum there and vanishes elsewhere. It lies in the range of \(E-\Phi\) even when tested on the full ordered space, since the sum including the missing entries is still zero. The different marked positions and positive matches are orthogonal on the bijective support. Thus the squared norm of the total defect is bounded by the sum of the squared norms of the stated tests on the original vector, including any nonbijective part. Formally the ordered projections onto the bijective zero-sum residual subspaces are subprojections of the respective tests, and their sum with the positive matches restricts to \(\Delta\) on the symmetric space.

For each nonidle branch \(a\) let \(G_a\) be the incoming boundary, respectively \(G,B,\bar B,\bar G\) in forward, inverse, transpose, conjugate order. Write \(\Delta^b\) for the controlled direct sum of \(G_a^\dagger\Delta_a G_a\), with zero on idle. On lengths through \(k\),
\[
  0\le \mathbb E_b Q^\dagger\Delta^b Q\le k \nu I,
  \qquad \nu=b_n\ \text{for §1},\qquad \nu=2/(D+1)\ \text{for Haar boundaries}.
\]
Here the expectation is over the boundary pair (denoted by the superscript in \(V^b,W^b\)), and the scalar on the right is the single-test bound. Indeed all other slots rotate unitarily and cancel, and there are at most \(k\) tests. The Haar two-copy twirls send the equal-label test on like signs to \((I+\mathrm{Swap})/(D+1)\), and the mixed test after EPR subtraction to \((I-\Phi)/(D+1)\). For the first identity a uniform unit vector has fourth moment \((I+\mathrm{Swap})/[D(D+1)]\), by phase symmetry and the independent complex Gaussian representation (the squared radius has second moment \(D(D+1)\)). Sum over basis vectors and partially transpose the second factor for the mixed identity.

**Lemma 3.2 (overlap through adaptive queries).** Start with the same sample-independent unit vector \(v_0=K_0\) with empty record. For arbitrary sample-independent adversary isometries \(U_i\) on the visible registers (including private workspace of the adversary), put
\[
 v_{i+1}=V U_{i+1} v_i,\qquad K_{i+1}=P W^b U_{i+1} K_i,
 \qquad P=\Pi_{\rm bij}P_{\rm add}.
\]
Here \(P_{\rm add}\) is a diagonal record projection accepting the empty record, preserving lengths, and satisfying
\(\mathbb E_b\|(I-P_{\rm add})Qv_j\|^2\le p\) for \(1\le j\le k\).
Use the inner product averaged over the same boundaries throughout. With \(\nu\) the single-test bound above and \(\eta_{k,n}=32(k+4)2^{-n/2}\), set
\[
 A_i(\nu,p)=i\big(\eta_{k,n}+\sqrt{k\nu}+\sqrt p\big).
\]
Then for \(0\le i\le k\),
\[
  1-\operatorname{Re}\langle K_i,Qv_i\rangle\le A_i(\nu,p),\qquad
  \|K_i-Qv_i\|^2\le 2 A_i(\nu,p),\qquad
  0\le 1-\|K_i\|^2\le 2 A_i(\nu,p).
\]
The two applications use \(p=0\) for Haar and \(p=(k^4+9k^2)b_n\) for §1 with the restrictions of §3.4.

*Proof.* All trajectories have norm at most one. Write \(x=U_{i+1}K_i,\ y=U_{i+1}v_i\). Moving \(P\) to the reference side in \(\langle P W^b x,Qv_{i+1}\rangle\) costs at most \(\sqrt p\) by Cauchy–Schwarz, since \(W^b x\) is bijective. Replacing \(QVy\) by \(V^b Qy\) then costs at most \(\eta_{k,n}\). By §3.1 and bijectivity of \(x\), including on idle,
\[
 \langle W^b x,V^b Qy\rangle
   =\langle x,Qy\rangle-\langle x,\Delta^b Qy\rangle
   =\langle K_i,Qv_i\rangle-\langle x,\Delta^b Qy\rangle.
\]
Although \(x\) depends on the boundaries, Cauchy–Schwarz in the averaged space gives
\[
 |\langle x,\Delta^b Qy\rangle|
 \le \|x\|\big(\mathbb E_b\langle Qy,\Delta^b Qy\rangle\big)^{1/2}
 \le \sqrt{k\nu}.
\]
We used \(0\le(\Delta^b)^2\le\Delta^b\) and only the independence of \(y\) from the boundaries. The initial overlap is one, proving the first bound by addition. The distance identity gives the second, and \(2\operatorname{Re}\langle K_i,Qv_i\rangle\le\|K_i\|^2+1\) gives the third. \(\square\)

### 3.3 Identification of the reference

Take independent Haar boundaries for this paragraph only and \(P_{\rm add}=I\). Use a uniform permutation \(\pi\) of the \(D\) labels and independent uniform fifth roots of unity \(u_x\). In their probability Hilbert space embed a bijective signed record \(R\) of size \(s\) as the function
\[
 \sqrt{D(D-1)\cdots(D-s+1)}\,
 \mathbf1\{\pi\supset R\}\prod_{(x,y)\in R}u_x^{\sigma(x,y)} .
\]
This is an isometry by counting and phase orthogonality. Conflicting permutation entries give disjoint supports, and otherwise the signed inputs distinguish the records. In this embedding the compressed oracle \(|x\rangle\mapsto u_x|\pi(x)\rangle\) equals \(W\) through the query cutoff. A fresh input forces insertion with coefficient \(1/\sqrt{D-s}\), a negative edge at that input cancels with the adjoint coefficient, and a positive edge changes phase exponent from 1 to 2, which is absent from any valid record modulo five. Thus the last case contributes zero. For cancellation, the imposed permutation still includes the deleted edge, giving the coefficient \(1/\sqrt{D-s+1}\). Conjugate and adjoint branches give the prescribed sign and direction changes.

For clarity, in a compression identity one must also ensure that labels allegedly removed from a record cannot be replaced by different outputs of the same inputs. This is automatic since the permutation fixes every common input's output and is injective. The normalized empty sample vector is the constant function one.

The physically sampled oracle with those boundaries is Haar by invariance. Its one-step action on embedded \(K_i\), projected back to the embedded space, is exactly embedded \(K_{i+1}\). The squared error of keeping only the projection is \(\|K_i\|^2-\|K_{i+1}\|^2\). Put \(A_{\rm H}=A_k(2/(D+1),0)\). Telescoping the vector errors along the same sampled oracle and applying Cauchy–Schwarz gives total distance at most \(\sqrt{k(1-\|K_k\|^2)}\le\sqrt{2k A_{\rm H}}\). By Lemma 3.2 the distance from \(K_k\) to \(Qv_k\) is at most \(\sqrt{2 A_{\rm H}}\). The embedding and the sampled rotation act on private registers alone. Thus the trace norm difference between the Haar-averaged output and the visible reduction of \(v_k\) is at most
\[
  2\big(\sqrt{2k A_{\rm H}}+\sqrt{2 A_{\rm H}}\big).
\]
Indeed the trace norm difference of the reductions of any two vectors of norm at most one is at most twice their distance, by expanding the difference of outer products and tracing out the private registers. This comparison can be made separately in each of the two spaces.

### 3.4 Restrictions for the actual boundaries

Return to the boundaries of §1. From here on include the length cutoff \(\le k\) in \(P\) on both sides of every compression, which does not alter any trajectory through query \(k\). In addition to bijectivity require the following.

1. For each sign the XOR map on the Cartesian product of input and output sets is injective.
2. The XOR labels of actual positive edges and actual negative edges are disjoint.
3. All pairs of inputs and all pairs of outputs have distance exceeding \(100\rho n\) on every chunk, regardless of sign.

In \(P_{\rm add}\) implement the first test by excluding equal XORs on different input slots and different output slots within one sign. For the third test exclude only **nonzero** differences small on some chunk. Bijectivity covers all zero differences and other possible violations of test 1.

For test 1, resolve the output XOR into its orthogonal projectors and use the same-sign estimate on the input pair, independently of the output boundary. Since the output projectors sum to identity, this costs at most \(b_n\) per slot choice and \(k^4 b_n\) in total.

For test 2 the forbidden projector is \(\sum_a Q_a\otimes Q_a\) on the corresponding input and output pairs. The nonzero XORs together cost at most \(b_n\) per mixed pair by the same summation with the mixed estimate. At zero the two averaged factors are contractions within \(b_n\) of \(\Phi\), so the product differs from \(\Phi\otimes\Phi\) by at most \(2b_n\). The latter projector annihilates \(v_i\) since no identical edge in both signs ever occurs. Every creation adjoins an edge with one new endpoint, every adjoint deletes an edge, and the same holds for the individual operations inside the projections in \(V\). Thus the bipartite multigraph remains a forest. Summing over mixed pairs costs at most \(3k^2 b_n\).

Test 3 costs at most \(6k^2 b_n\) over two sides and three chunks by the second bound of §1, since nonzero differences require no EPR subtraction. The diagonal union bound therefore gives \(p=(k^4+9k^2)b_n\) in Lemma 3.2. Write \(A_{\rm B}=A_k(b_n,p)\). This trajectory \(K_i\) uses the actual boundary pair but no core data.

### 3.5 Encoding the core

For an allowed record the three signed sets of inputs, outputs and XORs encode it uniquely, by the first two restrictions and bijectivity. Denote this isometry by \(J\). On the XOR set apply the symmetric tensor power \(\mathcal H\) of the Hadamard transform separately for each sign. Write \(S=\mathcal H J\). Use signed multiset registers for the transformed middle locations, retaining both endpoint sets. At a location \(z\) the formal forward middle update is \(a^\dagger_{+,z}+a_{-,z}\), with the usual square-root factors for creation and its adjoint, and total length cut off at \(k\). Its norm is at most \(2\sqrt{k+1}\). The formal endpoint updates are signed insertion or cancellation compressed to distinct sets, of norm at most one.

Place the middle update between two query Hadamards. Undoing the memory transform, this formal update from input \(x\) to output \(y\) becomes
\[
        D^{-1/2}(a^\dagger_{+,x\oplus y}+a_{-,x\oplus y}),
\]
since \(\sum_z H_{y,z}H_{z,x}H_{z,d}=D^{-1/2}\mathbf1_{d=x\oplus y}\). With the two endpoint updates before and after it, compression by \(S\) thus gives \(P W P\) within \(2k/D\) in norm. Indeed a positive insertion must increase the counts at both endpoints and the middle label, hence represents the unique added edge by XOR injectivity on the target record. Negative deletion works by injectivity on the source. The only surviving multiplicity factors are one. At old size \(s\), the creation coefficient \(1/\sqrt D\) replaces \(1/\sqrt{D-s}\), a relative change \(1-\sqrt{1-s/D}\le k/D\) on a contraction, and deletion is the adjoint case. The same proof holds after exchanging signs and taking adjoints. For the idle branch there is no update.

### 3.6 Middle locations

In the embedding \(S=\mathcal H J\), acting on the middle set only with the memory transform, the squared norm on nonseparated middle locations is negligible, uniformly over unit vectors in \(P\). It is essential to keep the endpoint sets as registers. Fix them and use the ordered tensor embedding of the middle symmetric powers. For any two middle slots the forbidden computational locations have difference in a set \(E\) of size at most \(D\exp(-c_5 n)\) by a binomial bound. After the tensor Hadamards this projector has diagonal entries \(|E|/D\) and hence all entries bounded by that number. Other slots are unchanged. At fixed endpoints each of the two original XOR labels has at most \(k^2\) possibilities, so the compression to these slots has norm at most \(k^4 |E|/D\) by row sums. Sum over slot pairs. This also controls repeated middle locations.

Let \(h\) consist of all public angle data of the three layers, independently of the boundaries. Let \(P_h\) project onto triples of good signed sets for these respective data, rejecting repetitions within each set and setting \(P_h=0\) on any global failure of §2.1(3–4). We work before the physical spectral cutoff on the core. For any vector \(v\) on \(P\) independent of \(h\),
\[
  \mathbb E_h\|(I-P_h)Sv\|^2\le \chi_{k,n}\|v\|^2,\qquad
  \chi_{k,n}=k^6 e^{-\sqrt n}+3p_{k,n}.
\]
Indeed \(|E|/D\le e^{-\sqrt n}\) eventually in the preceding calculation, and there are at most \(k^2\) slot pairs. On separated triples use the three fixed-set bounds at the start of §3, summing against the squared coefficients of \(Sv\) since the test is diagonal. This includes the empty record.

### 3.7 Compression and adaptive queries

Write \(f\) for the three layers' Boolean function samples. Conditional on \(h\), each row function is unbiased and \((2k+1)\)-wise independent, with independent functions across bits, rows and layers. For fixed \(h\) let
\[
 T_h=(T_2\otimes T_4\otimes T_3)P_h S
\]
map \(P\) to the probability Hilbert space of \(f\), ordered by endpoints then middle as in §3.5. Write \(\mathcal T v:h\mapsto T_h v\) for the map into the joint space of \(h,f\), acting trivially on visible registers. The ideal physical oracle \(O\) acts there by multiplication by \(O_{b,h,f}\), the controlled boundary-dressed query with forward core \(F_4 H F_3 H F_2\), including the other three branches and idle. Thus \(\mathcal T^*O\mathcal T=\mathbb E_h T_h^* O T_h\), where \(T_h^* O T_h\) already takes the inner product over \(f\) at one common sample.

**Lemma 3.7 (averaged compression and reuse of the core).** Fix the boundaries \(b\). Let \(\mathcal A^b\) denote the formal controlled query of §3.5 with these boundaries, so \(\|\mathcal A^b\|\le M_k=2\sqrt{k+1}\). Set
\[
 g_n=(1+\sigma_n)^3-1,\qquad
 z_{k,n}=g_n+\chi_{k,n},\qquad
 d_{k,n}=g_n+2M_k\sqrt{\chi_{k,n}}+2k/D .
\]
For any \(u,v\) on \(P\), with arbitrary reference registers, fixed conditional on \(b\) before sampling \(h,f\),
\[
 \left|\mathbb E_h\langle Su,(P_h\mathcal A^bP_h-\mathcal A^b)Sv\rangle\right|
 \le 2M_k\sqrt{\chi_{k,n}}\,\|u\|\|v\|.
 \tag{1}
\]
Consequently, on \(P\),
\[
 \|\mathcal T^*\mathcal T-I\|\le z_{k,n},\qquad
 \|\mathcal T^*O\mathcal T-PW^bP\|\le d_{k,n}.
 \tag{2}
\]
For the trajectory \(K_i\) of §3.4 let \(\psi_0\) be the constant physical initial vector and \(\psi_{i+1}=O U_{i+1}\psi_i\) using **the same** \(b,h,f\) at every step. In the joint norm, now also averaging the boundaries,
\[
 \|\psi_k-\mathcal T K_k\|
 \le R_{k,n}:=\sqrt{\chi_{k,n}}+
 \sqrt{2k A_{\rm B}+2k^2(z_{k,n}+d_{k,n})}.
 \tag{3}
\]

*Proof.* For (1) expand the operator difference as
\[
 -(I-P_h)\mathcal A^b-P_h\mathcal A^b(I-P_h).
\]
Move the first missing projection onto \(Su\). The absolute value of the integrand is at most
\[
 M_k\big(\|(I-P_h)Su\|\|v\|+\|u\|\|(I-P_h)Sv\|\big).
\]
Cauchy–Schwarz in \(h\) and §3.6 give (1). In particular this step tests just the two exterior record vectors.

For (2), at fixed \(h\) the three good-set projections are a tensor product. In the absence of a query each Gram factor differs from identity on its good subspace by at most \(\sigma_n\). Hence
\(\|T_h^*T_h-S^*P_h S\|\le g_n\). Also
\(0\le I-\mathbb E_h S^*P_h S\le\chi_{k,n} I\) by §3.6. This proves the first inequality and gives the pointwise upper bound \(\|T_h\|^2\le1+g_n\).

For a forward query, at fixed input \(x\), intermediate label \(z\) and output \(y\), contraction in the function spaces gives, between \(S^*\) and \(S\), the tensor product
\[
 H_{y,z}H_{z,x}\,
 (T_2^*M_xT_2)\otimes(T_4^*M_yT_4)\otimes(T_3^*M_zT_3)
\]
on the good subspaces, extended by zero, before dressing by the boundaries. This is exact by conditional independence of the three layers. Reassemble the sum as three address-controlled operators separated by query Hadamards. Each controlled operator is a direct sum, so replacing it by its formal good-set update costs at most \(\sigma_n\) in norm, without a factor for the number of addresses. On the middle good sets the surviving creation and deletion coefficients are one, as all locations are distinct. Each formal good-set update is a contraction. Each memory projection commutes past the other two layers, so the replaced product equals \(S^*P_h\mathcal A^b P_h S\) after boundary dressing. Telescoping gives error at most
\(\sigma_n[1+(1+\sigma_n)+(1+\sigma_n)^2]=g_n\).
Conjugation reverses phase signs, adjunction reverses the order and takes adjoints, and idle uses the Gram estimate. The controlled sum takes the maximum error. On a global failure both compressions vanish. Average, apply (1), and use the \(2k/D\) estimate of §3.5 to obtain (2).

For (3) distinguish the physical state from its embedded comparison vector. For fixed \(b\), the recursion \(K_{i+1}=P W^b U_{i+1}K_i\) never uses \(h,f\), even with previous answers stored coherently. The operations \(U_{i+1}\) are fixed isometries on those registers and commute with \(\mathcal T\). Hence (2) applies to \(u=K_{i+1}\), \(v=U_{i+1}K_i\). Their embedded versions use the same \(h,f\). Explicitly, conditional on \(b\),
\[
 \begin{aligned}
 &\langle\mathcal T K_{i+1}, O U_{i+1}\mathcal T K_i\rangle\\
 &\quad=\mathbb E_{h,f}\langle (T_h K_{i+1})(f), O_{b,h,f} U_{i+1}(T_h K_i)(f)\rangle\\
 &\quad=\langle K_{i+1},(\mathcal T^*O\mathcal T) U_{i+1}K_i\rangle .
 \end{aligned}
\]
This is an inner product of two functions of a single sample. Since \(P W^bP U_{i+1}K_i=K_{i+1}\), the real part differs from \(\|K_{i+1}\|^2\) by at most \(d_{k,n}\), using pointwise contractivity of the record computation. Average also over \(b\). The squared one-step distance therefore satisfies
\[
 e_i^2:=\|O U_{i+1}\mathcal T K_i-\mathcal T K_{i+1}\|^2
 \le \|K_i\|^2-\|K_{i+1}\|^2+2z_{k,n}+2d_{k,n}.
\]
The actual \(\psi_i\) generally depends on the entire core. For such vectors the fixed-vector estimate of §3.6 need not apply. Instead use the exact recurrence
\[
 \psi_{i+1}-\mathcal T K_{i+1}
 =O U_{i+1}(\psi_i-\mathcal T K_i)
   +(O U_{i+1}\mathcal T K_i-\mathcal T K_{i+1}).
\]
The first term preserves the previous error norm pointwise because \(U_{i+1}\) is an isometry and the oracle is unitary for each sample. There is no resampling or conditioning on an adaptive transcript. The initial distance is at most \(\sqrt{\chi_{k,n}}\) since the empty embedding is constant one wherever accepted. Now \(\sum_{i<k} e_i\le\sqrt{k\sum_{i<k} e_i^2}\), and \(1-\|K_k\|^2\le2 A_{\rm B}\) by Lemma 3.2. This proves (3). \(\square\)

For \(z_{k,n}<1\) the private polar isometry of \(\mathcal T\) differs from it by at most \(z_{k,n}\), since \(|\sqrt t-1|\le |t-1|\) for \(t\ge0\). Thus (3) bounds the distance to the isometrically embedded \(K_k\) by \(R_{k,n}+z_{k,n}\). Comparing visible reductions as in §3.3 and applying Lemma 3.2 on both sides of the common \(v_k\), the ideal acceptance gap is at most
\[
 E_{k,n}=2\big(R_{k,n}+z_{k,n}+\sqrt{2 A_{\rm B}}
                  +\sqrt{2k A_{\rm H}}+\sqrt{2 A_{\rm H}}\big).
\]
This bound is nondecreasing in \(k\) and negligible at every fixed polynomial cap. It also bounds the trace norm difference of the visible outputs.

## 4. Function implementations

### Quantitative function assumption and instantiation

Here is the precise subexponential post-quantum LWE convention used for the computational part. As in the matrix-product PRF route of Schuster et al. (arXiv 2509.26310, §4.3), it is a **large modulus** assumption. For security parameter \(\lambda\) use dimension \(\lambda\), modulus \(q=2^{\lceil\lambda^{1/8}\rceil}\), and the symmetric discrete Gaussian \(\chi\) on the integers proportional to \(\exp(-\pi z^2/\lambda^2)\). Assume decision LWE with these parameters, uniform secret and polynomially many samples is indistinguishable from uniform with advantage at most \(2^{-\lambda^a}\) for quantum circuits of size at most \(2^{\lambda^a}\), for some fixed \(a>0\) and all sufficiently large \(\lambda\). For the construction take \(\lambda=2^{\lceil\log_2 L\rceil^2}\), so \(\lambda=n^{o(1)}\) and \(\lambda^a\) dominates every fixed power of \(L\). We use the circuit formulation to allow the external length \(n\) in the reduction. We make no inference from solely polynomial-modulus LWE.

We instantiate the matrix construction in Zhandry (IACR ePrint 2012/182, Construction 3 and Theorem 6.1), using a shifted rounding convention and one output bit. We supply the short-input argument, including why polynomial sample complexity suffices. Let \(m=L^2\). The key consists of a uniform row \(v\in(\mathbb Z/q)^\lambda\) and \(m\) independent \(\lambda\times\lambda\) matrices \(S_j\) of independent \(\chi\) entries. The output on \(x\in\{0,1\}^m\) is the most significant bit of the first coordinate of
\[
 v S_1^{x_1}\cdots S_m^{x_m}\pmod q,
\]
using representatives from 0 through \(q-1\). Gaussian samples in key generation and reductions can be generated to total variation error \(2^{-\Omega(\lambda)}\) per entry in polynomial time given uniform random bits. The tail outside \([-\lambda^2,\lambda^2]\) is \(\exp(-\Omega(\lambda^2))\) by summing a geometric bound. Compute the finitely many weights to \(O(2^{-2\lambda})\) absolute precision, normalize and round their cumulative probabilities to a grid of mesh \(2^{-2\lambda}\). For instance, use the Taylor polynomial of degree \(\lambda^4\) for exponential arguments of size \(O(\lambda^2)\) with exact rational arithmetic, approximating \(\pi\) to \(4\lambda\) bits via Machin's arctangent formula. Taylor's remainder bound and the geometric convergence at arguments \(1/5,1/239\) suffice.

First justify the matrix form of the assumption. For any polynomial number \(M\) of rows, the distribution
\[
             [A,AS+E]
\]
with uniform \(M\times\lambda\) matrix \(A\), fresh small matrix \(S\) as above and independent \(M\times\lambda\) errors \(E\) of law \(\chi\) entrywise, is computationally indistinguishable from uniform. For a single column, use \(2\lambda\) extra ordinary LWE samples and extract \(\lambda\) rows forming an invertible matrix \(A_0\) modulo two, hence modulo \(q\). Failure probability is below \(2^{-\lambda}\) by union over nonzero binary kernel vectors. For their right hand side \(b_0\) and the fresh samples outside the initial block \((A_1,b_1)\) return \(A=-A_1A_0^{-1}\), \(b=b_1+A b_0\). In the LWE case this gives \(b=A e_0+e_1\) with \(A\) uniform independent of the errors, since selection used only the initial sample matrix. In the uniform case \(b\) is independent uniform. Replace columns one by one, sampling the others conditionally on the common \(A\). The cost in advantage is at most a factor \(\lambda\), plus exponentially small terms.

For uniform \(M\times d\) matrix \(W\) modulo \(q\) and uniform binary row \(r\) of length \(M\), the expected statistical distance of the conditional law of \(rW\) given \(W\) from uniform is at most
\[
 \tfrac12\sqrt{q^d 2^{-M}}.
\]
Two distinct binary rows differ by a unit at some coordinate, so the chance they agree after multiplication is \(q^{-d}\). The expected collision probability is at most \(q^{-d}+2^{-M}\). Subtract \(q^{-d}\) and use Cauchy–Schwarz for the claimed distance. For \(R\) comprising \(s\) independently sampled rows, the analogous bound for \(RW\) is at most \(s\) times as large by conditional independence. Take \(M=2\lambda\log_2 q+4L^4\). For \(d\le2\lambda\) and \(s\le2^m\) this is negligible in \(n\).

Consider the **entire truth table**. Hybrid \(j\) replaces the row after the first \(j\) bits by an independent uniform row for each length-\(j\) prefix, then evaluates the remaining matrix product and the stated bit. At \(j=0\) this is the keyed family and at \(j=m\) it is a random Boolean table. For the transition from \(j-1\) to \(j\), take the matrix challenge \([A,B]\), sample \(R\) with \(2^{j-1}\) binary rows as above and form \([RA,RB]\). For each prefix use its row on the left for bit zero and on the right for bit one, and apply the fresh common suffix matrices. The uniform case is within negligible statistical distance of hybrid \(j\) by the preceding bound for \(d=2\lambda\).

In the LWE case the rows for bit one are \((RA)S+RE\). First omit \(RE\). The resulting table is statistically close to hybrid \(j-1\) by the bound for \(d=\lambda\), with \(S\) and the suffix independent of \(RA\). To restore the perturbation, except with negligible probability all small entries have absolute value at most \(\lambda^2\). After the suffix, each coordinate perturbation has an integer lift bounded by
\[
 \Delta=M\lambda^2(\lambda^3)^m = 2^{O(L^2(\log L)^2)} .
\]
Before perturbation, under the ideal uniform prefix rows, each first coordinate is uniform modulo \(q\) conditional on the matrices whenever the corresponding matrix product applied to the first basis column has an odd coordinate. With probability \(1-2^m m(3/4)^\lambda\) or greater this holds for all words. Indeed in the reverse product every independent matrix sends a fixed nonzero binary column to zero modulo two with probability at most \((3/4)^\lambda\), since the parity of a Gaussian entry has both probabilities at least \(1/4\) for large \(\lambda\). The alternating sum of the unnormalized weights has magnitude at most one by monotonicity on each half-line, while their sum grows at least linearly. The identity factors preserve the column. An odd coordinate is a unit modulo \(q\), proving uniformity. A union bound now gives probability at most \(2^m 4(\Delta+1)/q\) of any first coordinate within \(\Delta\) of a most-significant-bit boundary, besides the stated exceptional probabilities. Transfer that event bound to \(RA\) by statistical distance. This needs no independence of \(RE\) from \(RA\). Hence restoring the perturbation changes the Boolean table only with negligible probability.

Even a quantum computation using the full classical table is therefore covered. The reductions take size \(\operatorname{poly}(2^m,\lambda,n)\), including reversible table lookup for polynomially many quantum queries, which is below \(2^{\lambda^a}\). The \(m\lambda\) hybrid loss and any polynomial number of independent tables preserve negligible advantage in \(n\). In particular the security applies to coherent queries and inverse computation.

Evaluation has uniform polynomial size and threshold depth \(O(\log\lambda)\). Use a balanced tree of matrix products. Each entry of a product is a sum of polynomially many shifted partial-product bits from the schoolbook rule, reduced by discarding high bits. To add polynomially many binary words at constant threshold depth, use blocks of \(b\) bits with \(2^b\) larger than the word count and polynomial in \(\lambda\). Compute each block's uncarried sum by threshold tests for every possible value, replicating input bits with their within-block weights. Split these sums into low digits and shifted high digits. Only two words remain, whose carries are parallel disjunctions over generating positions with intervening propagating positions. These circuits can be listed with logarithmic-space counters, and the key entries may be hardwired after sampling. Alternatively one can expand the arithmetic to bounded fan-in depth \(O(\log\lambda)\) per level by three-to-two carry-save addition followed by a parallel carry computation, giving Boolean depth \(O(\log^2\lambda)\).

### Boolean evaluation on one target

For the design ensemble \(\mathcal D_{n,\kappa}\) choose the integer cap \(\kappa\ge1\) **before** sampling. In every row of each layer, independently for each of the three bits, sample \(2\kappa+1\) independent uniform field elements \(a_j\) and use
\[
       x\longmapsto \ell_0\left(\sum_{j=0}^{2\kappa}a_j x^j\right),
       \qquad x\in\mathbb F_{2^m},\qquad m=L^2 ,
\]
with a fixed nonzero binary linear functional \(\ell_0\) in a polynomial basis. The degree bound is \(2\kappa\), allowing a zero leading coefficient. At any \(s\le 2\kappa+1\) distinct addresses the first \(s\) columns of the evaluation matrix are invertible by Vandermonde, giving independent uniform field values and hence independent unbiased bits. For every \(k\le\kappa\) this supplies all \(2k+1\) values required in §2.2. Only the record cutoff in the analysis may change with \(k\). In particular one takes \(\kappa=k_{\max}=\lfloor n^{\delta/2}\rfloor\) once for the whole range.

One defining polynomial of degree \(m\) suffices for the entire sample. Condition on its choice throughout §3, whose estimates are uniform in it. If required, sample it by testing uniform monic binary polynomials. At least \((2^m-\sum_{j\le m/2}2^j)/m\) are irreducible, by counting elements outside all proper subfields. A candidate is reducible exactly when it shares a factor with some \(X^{2^j}-X\) for \(1\le j\le m/2\), testable by modular squaring and polynomial gcd. Capping at \(m^3\) trials and returning the identity sample on failure costs at most \((1-1/(2m))^{m^3}\le e^{-m^2/2}\) in acceptance probability for large \(m\).

For explicit depth bounds put \(s_m=\lceil\log_2 m\rceil\) and \(t_\kappa=\lceil\log_2(2\kappa+1)\rceil\). Compute each \(\ell_0(a_j x^j)\) separately using at most \(t_\kappa\) Frobenius images of \(x\), selected by the binary digits of \(j\), and the coefficient as one more factor. Unused factors are one. In fan-in-two AND and unary NOT, a two-bit XOR has depth at most four. Each Frobenius map and the final functional have depth at most \(4s_m\) by binary linearity. Each component of a field product is a parity of at most \(m^2\) pair products, of depth at most \(1+8s_m\). A balanced tree therefore gives depth at most
\[
 d_\kappa=8s_m+(1+8s_m)\lceil\log_2(t_\kappa+1)\rceil .
\]
For \(\kappa\le n^{\delta/2}\) we have \(t_\kappa\le(\delta/2+3)L\). Thus the same \(O_\delta((\log L)^2)\) bound applies to every monomial and coefficient choice.

In the computational construction each row function uses an independent PRF key as above. A polynomial-size threshold gate on unweighted bits has fan-in-two depth \(O(\log\lambda)\) by carry-save summation followed by carry lookahead. Polynomial-bit integer weights can also be summed in that depth. Thus each keyed bit has fan-in-two depth \(O((\log L)^4)\). Fixing the key just sets constants.

To evaluate either type on a **single target qubit**, represent a Boolean value by \(I\) or a fixed nontrivial traceless special unitary, say \(iX\). A depth-\(d\) formula over AND and NOT can be realized with \(O(c^d)\) single-qubit gates controlled by literals, plus fixed gates. Here are details avoiding any assumption about the target's initial state. At each AND keep the first true output \(iX\) and convert the second to \(e^{i\pi Z/4}\) as follows. To convert a true \(iX\) to any desired \(e^{itZ}\), use its group commutator with \(e^{-itZ/2}\), since \(iX\) reverses \(Z\). This conversion is the identity on false. The commutator of the two converted children equals \(-iZ\) on two true inputs and the identity otherwise. A constant conjugation sends \(-iZ\) to \(iX\). NOT maps the argument \(U\) to \(iX U^\dagger\). All conversions use a constant number of calls per node, giving \(2^{O((\log L)^4)}\) length for the keyed case and \(2^{O((\log L)^2)}\) per field monomial. The commutator \(U V U^\dagger V^\dagger\) equals the identity whenever one operand is the identity, even when the other is arbitrary.

Counting a literal or local rotation as one instruction, the length at depth zero is one. At depth \(d\ge1\) the AND uses two copies of one child and four of the other, plus at most six fixed gates, and NOT needs just one copy and one gate. Thus length is bounded by \(12^d\). For the field polynomial multiply the \(2\kappa+1\) outputs \(I\) or \(iX\), giving the parity up to a central sign which cancels in the later commutator. This costs at most \((2\kappa+1)12^{d_\kappa}\) instructions. The computational circuit uses one keyed evaluation and has no cap factor.

## 5. From discontinuous bits to weak pulses

We specify the phases on **every** address and compile them. It is important that the ideal off-threshold rule can be simulated knowing only function values, without executing a keyed program on ambiguous inputs. All approximation errors below can be made \(\exp(-\Omega(L^{3/2}))\) in operator norm uniformly over the whole control basis.

### 5.1 Smooth control

For a scalar \(t\in[-1,1]\) define a clipped step at \(a\) with half-width \(b\) as follows. Evaluate the probability that an odd number \(M\) of independent coins with mean \(1/2+(t-a)/4\) have a majority of successes. Use its polynomial in \(t\) on \((a-b,a+b)\) and the exact values zero below and one above this interval, including its endpoints. Choose \(M\) the least odd integer at least \(128L^2/w^2=128L^{18}\). For \(b\ge w/4\) Hoeffding's bound makes the uniform difference from the original polynomial at most \(\exp(-M b^2/8)\le e^{-L^2}\). All cutoffs below have \(|a|<1\).

Use \(t=\cos\theta\) and the step at zero with half-width \(w\) for the hash literal. Feed this scalar \(p\) as the rotation \(\exp(i\pi p X/2)\). For a safety flag use the sum of the two steps with \(t=\cos\theta,-\cos\theta\), \(a=2w,b=w/2\). The safety rotation is identity if \(|\cos\theta|\le 3w/2\) and equals \(iX\) if \(|\cos\theta|\ge5w/2\). Take the balanced AND word of the safety flags, and form a final AND with the word evaluating the Boolean function. Call the resulting special unitary \(V\).

If any literal is ambiguous, at least one safety rotation is exactly identity. The AND word and final AND are then identity, for every function program. If none is ambiguous the program evaluates its bit exactly up to a central sign, and the final commutator depends on that bit alone, including when a safety rotation is intermediate. On a flat address \(V\) is \(I\) or \(iX\) according to that bit. These are exact statements about the clipped ideal program.

For each of the three independent bits, conjugate its \(V\) by \(R_y(t)=\exp(-itY/2)\) through angle \(0,\eta/2\), or \((\eta-\pi/2)/2\), respectively, obtaining \(W\). Define the ideal phase on **all** inputs to be the product of
\[
             \exp(i\beta x_j |W_{10}|^2).
\]
The subscript denotes a matrix entry with rows and columns numbered from zero. A conjugated \(iX\) has squared off-diagonal modulus equal to the cosine squared of the rotation angle. This gives §2 on flat inputs and the required dependence on one hash per row everywhere else.

### 5.2 Diagonal extraction and cost

Write \(Z\) now for the target Pauli matrix and \(A=WZW^\dagger\). Since \(W\) is a two-dimensional unitary,
\[
       (A+ZAZ)/2=(1-2|W_{10}|^2)Z .
\]
Consequently a local \(Z\) rotation and evolution under the average of these two conjugates suffice to implement the desired diagonal phase on the target, uniformly on all superpositions. Exponentials of either conjugate require one use each of \(W,W^\dagger\) and local gates. This procedure does not require a known state of the target. The same identity for a Y-axis rotation of angle \(r\theta\) gives a controlled \(\cos(r\theta)Z\) generator. Thus any rotation about a fixed axis through a polynomial in \(\cos\theta\) of polynomial degree in \(L\) and bounded range is implementable by its cosine expansion. Coefficients have magnitude bounded by twice the range, by Fourier integration. For the majority polynomial they can be computed from the binomial expansion and the cosine power formula with polynomially many bits and operations in \(L\). The literal and safety rotations thus use a polynomial number of such cosine evolutions. Replacing ideal clipped functions by those polynomials changes each rotation negligibly, uniformly on all inputs.

Here are uniform constants for both uses of a two-term average. The desired phase is
\[
 e^{i\beta Z/2}\exp\!\left(-i(\beta/2)(A+ZAZ)/2\right).
\]
For a cosine term the time multiplying the corresponding average is the coefficient of the cosine in a single majority polynomial scaled by \(\pi/2\). Its magnitude is at most \(\pi\) since the unscaled polynomial takes values in \([0,1]\) on the entire interval. Implement the two parts of a safety rotation separately. Thus the sum of the norms of the two scaled generators is at most \(\pi\) at either level.

Use the symmetric order-two formula and recurse from order \(2a-2\) to order \(2a\) by taking four copies scaled by \(p=(4-4^{1/(2a-1)})^{-1}\) and one central copy scaled by \(1-4p\). Time symmetry makes the logarithm odd near zero, and the coefficient of the leading error cancels because \(4p^{2a-1}+(1-4p)^{2a-1}=0\). This proves the order inductively by Taylor expansion at zero. All recursive scales have magnitude at most one. Each step uses at most \(3\cdot5^{a-1}\) exponentials with sum of scaled generator norms at most \(\pi 5^{a-1}/r\) at step size \(1/r\). Set
\[
 a=\lceil L^{3/4}\rceil,\qquad r=\lceil 5^a\exp(4L^{3/4})\rceil,\qquad
 J_0=3r5^{a-1},\qquad u=4\cdot 5^a/r.
\]
The power-series tails of the product and the exact exponential after degree \(2a\) are each bounded by \(e^u u^{2a+1}\), by majorizing the series coefficients by those of the scalar exponential. Telescoping \(r\) unitary steps gives at most \(J_0\) exponentials and error
\[
 \xi_n=2r e^u u^{2a+1}\le e^{-6 L^{3/2}}
\]
eventually, since \(u\le4e^{-4L^{3/4}}\) and \(\log r=O(L^{3/4})\). These bounds hold on one target in each fixed control block. Taking the maximum over blocks introduces no dimension factor.

Rows with distinct targets in one batch have common control sites, are block diagonal in their signs, and commute across targets. They can execute all their local gates simultaneously. Conditional rotations about a fixed axis are reduced to the Z axis by local rotations. A simultaneous angle pulse of unit multiplier uses the matrix of row signs with coefficients \(\alpha\) and separate local offsets. For bounded spectral norm as in §1, its pair Hamiltonian obeys both bounds by the same bilinear-form estimate. A multiplier \(r\) costs \(O(1+|r|)\) time, and all needed multipliers are polynomial in \(L\). Targets can be synchronized by using the same formula topology and signs, changing only the local constants. For example, arbitrary fixed target rotations in a word are implemented separately from signal pulses. Where different targets might need different hash coordinates in the same signal pulse, fix a common evaluation topology across rows, with keys and coefficients represented by hardwired **data bits** on its leaves. Thus each literal position uses the same hash coordinate on every target or is local on all targets. This preserves the independent sign matrix bound under reuse. Failure of any spectral test has negligible probability and can instead give a fixed identity sample. No address-dependent tests have to be executed in hardware.

More explicitly, in a batch with targets \(j\) and controls \(i\), use the diagonal generator
\[
         \sum_j u_j Z_j+\alpha\sum_{j,i} s_{ji}Z_j Z_i .
\]
Choose offsets in \([0,2\pi)\). For a fixed control word its action on target \(j\) is exactly \(\theta_j(x) Z_j\). A local change of basis thus gives \(R_y(r\theta_j(x))\) in time \(|r|/2\), reversing the generator for negative multipliers. The interaction norm is bounded by \(\alpha\|s\|_{\rm op}\sqrt{\#\text{targets}\cdot\#\text{controls}}\), and distinct roles ensure each pair occurs once. Because the target signs need never be read out, this construction applies also to states entangled with the controls. The two views execute successively.

For an explicit count, allow one unit of time per simultaneous local gate layer, with generator norm at most \(\pi\) per site by periodicity. A boundary pulse also fits one unit since \(\theta\le n^{-1/2}\). The displayed rectangular generator has pair strength \(\alpha\le n^{-1/2}\), and both kinds of pulses and all local layers have total norm at most \((2\pi+C_0)n\) by the spectral checks. A cosine of frequency \(j\le M\) uses conjugations by \(R_y(j\theta)\). Each exponential of a conjugate fits \(M+16\) time units, allowing the rotation and its inverse, local basis changes, the central rotation and the two optional \(Z\)'s. This also covers the smaller modulation multipliers in §5.1.

Let \(B_\kappa\) bound the number of instructions in one \(W\) of §5.1, counting each hash literal, safety flag, modulation rotation or local gate once. The final AND, balanced safety tree and two outer rotations fit
\[
 B_\kappa=12\big((2\kappa+1)12^{d_\kappa}+12^{s_m}+1\big).
\]
For a keyed bit use the same expression with \((2\kappa+1)12^{d_\kappa}\) replaced by its single word length \(2^{O((\log L)^4)}\) from §4. For either choice a single instruction takes time and incurs operator error at most, respectively,
\[
 t_* = 2(M+1)J_0(M+16)+4,\qquad
 \epsilon_*=\pi e^{-L^2}+2(M+1)\xi_n .
\]
Indeed there are at most two majority polynomials with at most \(M+1\) frequencies each, and the clipping errors are scaled by at most \(\pi/2\) each. The other instruction types fit the same bounds. In the outer diagonal extraction each of the \(J_0\) exponentials uses one \(W\), one \(W^\dagger\) and at most three local gates. Thus one bit phase costs at most
\[
 t_{\rm bit}=1+J_0(2B_\kappa t_*+3),\qquad
 \epsilon_{\rm bit}=\xi_n+2J_0 B_\kappa\epsilon_* .
\]
All error sums follow by telescoping products of unitaries, also for inverses. This accounts for both levels of simulation.

There are three core layers, two views, \(L^4\) batches per view, three bits per row and at most \(n\) simultaneous targets. Times take the maximum over synchronized targets and errors add. Including the two boundaries and two query-register Walsh transforms, the evolution time and the operator error on a successful sample are bounded by
\[
 \begin{aligned}
 T_{n,\kappa}&=2(2L^4+2)+2+18 L^4 t_{\rm bit},\\
 \epsilon_{n,\kappa}&=18 n L^4\epsilon_{\rm bit}.
 \end{aligned}
\]
These counts use exact local angles. If rounding them, one may implement commuting signal offsets as separate local gates within the same allowances. With operator error \(e^{-2 L^2}\) per local gate, add at most \(nT_{n,\kappa}e^{-2L^2}\) to \(\epsilon_{n,\kappa}\), since the time allowances include one unit per such layer. Keep the weak pair pulses unchanged. The two boundaries use \(2L^4\) sign matrices and the core uses at most \(6L^4(m+1)\), independent of word length because matrices are reused. Including the optional field search, a union bound on all exceptional sampling events gives
\[
 p_{\rm samp}=e^{-m^2/2}+[2+6(m+1)]L^4 e^{-n}.
\]
Returning the identity on failure respects both physical bounds. Counting boundary failures here is conservative since §1 already allowed their replacement.

To exhibit constants uniform over all \(\kappa\le n^{\delta/2}\), take \(L\ge\max\{2,\delta/2+3\}\) and put \(x=\log_2 L\). Then \(t_\kappa\le L^2=m\), \(s_m\le3x\), and \(\lceil\log_2(t_\kappa+1)\rceil\le s_m+2\). Thus \(d_\kappa\le150x^2\) and \(B_\kappa\le36(\kappa+1)12^{150x^2}\). Also \(M+16\le146L^{18}\) and \(J_0\le6\cdot 5^{2a}e^{4L^{3/4}}\le e^{13L^{3/4}}\). Using \(t_*\le8J_0(M+16)^2\), \(t_{\rm bit}\le6J_0 B_\kappa t_*\) and \(T_{n,\kappa}\le24L^4 t_{\rm bit}\) gives
\[
 \begin{aligned}
 T_{n,\kappa}
 &\le 1152 L^4 B_\kappa J_0^2 (M+16)^2\\
 &\le (\kappa+1)e^{26L^{3/4}}2^{30+40x+600x^2}
 \le (\kappa+1)e^{26L^{3/4}}2^{670x^2}.
 \end{aligned}
\]
Here \(1152\cdot36\cdot146^2<2^{30}\) and \(12<2^4\). Since \(t_*\ge2(M+1)\), we have \(\epsilon_{\rm bit}\le t_{\rm bit}(\pi e^{-L^2}+\xi_n)\). Including optional rounding gives
\[
 \epsilon_{n,\kappa}
 \le nT_{n,\kappa}\big(\pi e^{-L^2}+\xi_n+e^{-2L^2}\big)
 \le e^{-L^{3/2}}
\]
for all sufficiently large \(n\) depending only on \(\delta\) and the fixed construction constants. Indeed \(\log(nT_{n,\kappa})=O_\delta(L+L^{3/4}+x^2)\). The keyed word bound in place of the polynomial evaluation gives time \(\exp(O(L^{3/4}+(\log L)^4))\) with no cap factor, and the same eventual error estimate. No qubits were added.

## 6. Security transfer and exponents

**One design for all orders up to the cap.** Fix \(\delta>0\), set \(\kappa=k_{\max}=\lfloor n^{\delta/2}\rfloor\), and use the compiled law \(\mathcal D_{n,\kappa}\) of §§4–5. Couple the ideal and compiled samples by all their random choices. For this comparison the ideal law uses a fixed valid field on a failed field search, the boundary rule of §1, and unfiltered angles in the core. The compiled law returns identity on any sampling failure counted in \(p_{\rm samp}\). On success the controlled oracle difference has operator norm at most \(\epsilon_{n,\kappa}\) since adjoint, transpose and conjugation preserve that norm. The distance of the two unit output vectors is then at most \(k\epsilon_{n,\kappa}\) by telescoping at that same sample, so the acceptance gap is at most \(2k\epsilon_{n,\kappa}\). On failure use the trivial acceptance bound one. The exceptional event is paid once per sample. With \(\Pr_{\mathcal D}\) and \(\Pr_{\rm H}\) denoting averaged acceptance under this law and Haar, respectively, §3 gives
\[
 \sup_{0\le k\le\kappa}\ \sup_{\mathcal A:\,\le k\ {\rm queries}}
 \left|\Pr_{\mathcal D}[\mathcal A]-\Pr_{\rm H}[\mathcal A]\right|
 \le E_{\kappa,n}+2\kappa\epsilon_{n,\kappa}+p_{\rm samp}
 =n^{-\omega(1)} .
\]
Indeed pad a shorter algorithm with coherent idle calls and apply §3 at the cap, using \((2\kappa+1)\)-wise independence throughout. No union bound over algorithms or choice of a new law is involved. All terms remain negligible since \(\log(\kappa+1)=O_\delta(L)\) and even the slowest exponential decay in the bounds dominates every fixed power of \(n^{-1}\). In particular this covers parallel \(k\)-fold tests with arbitrary reference systems as well as the adaptive interface.

The time of this one law is bounded by
\[
 T_{n,\kappa}\le 2 n^{\delta/2}e^{26 L^{3/4}}2^{670(\log_2 L)^2}
 \le n^\delta
\]
eventually, since \(\log 2+26L^{3/4}+670(\log 2)(\log_2 L)^2=o(\log n)\). Choosing \(\kappa=k\) separately instead recovers the finer \((k+1)n^{o(1)}\) time for a specified order. Both choices concern physical evolution time.

**Computational transfer.** For computational security first use ideal random functions. Its distribution does not depend on a query cap, and §3 applies for every fixed polynomial cap. In the keyed case, replace row functions one at a time. Every other random row can be initialized by its entire table within the reduction size \(\operatorname{poly}(2^m,\lambda,n)\) of §4. Equivalently, for an adversary capped at \(k\) queries, \((2k+1)\)-wise independent functions suffice for these rows by expanding each physical amplitude and its conjugate. Each path sees at most one address per row per query, and at most \(2k\) such addresses occur in a product of amplitudes. An oracle reduction can implement the ideal diagonal phase reversibly by computing the hash, looking up the three bits, evaluating the safety word and the final commutator using just those bits, applying the scalar phase and uncomputing. This uses polynomially many elementary operations in the table size and system size, and is compatible with all four forms of access. The computation may use its own auxiliary space. It does not endow the physical evolution with that space.

For numerical precision in this reduction, when a literal is within \(5w/4\) of zero in absolute cosine the ideal word is already identity. A comparison with error below \(w/8\) and this cutoff therefore suffices to return identity or proceed with unambiguous hash bits. The unclipped polynomial approximates the safety word uniformly, so no discontinuous comparison at a clipping endpoint is needed. Polynomial bit precision suffices for all arithmetic including trigonometric evaluations, matrix products and the scalar phase. The resulting overhead remains within the bound in §4 even including the number of hybrids. Replacing the ideal samples by the compiled physical unitaries costs at most the per-sample approximation error times the query bound, plus the exceptional probability, by the unitary hybrid argument. Adjoint, transpose and conjugation preserve operator norm differences.

The cap-independent keyed time is also at most \(n^\delta\) eventually for every fixed \(\delta>0\). Since \(n^{-1/2}\le n^{-d}\) for \(0<d\le1/2\), the same implementation serves every allowed pair-strength bound. This gives a subpower overhead.

## 7. Obstruction to a uniform polylogarithmic design bound

For polynomially bounded \(k,T\) with \(T\ge1\), suppose
\[
                  n^3 T^2\log n=o(\sqrt{k}).
\]
Every ensemble of two-local evolutions with \(\|H(t)\|\le Cn\) and duration at most \(T\) has a \(k\)-query distinguisher with constant advantage. The constant \(C\) is independent of \(n\), time and sample. No derivative bound on the controls is needed.

Pad each evolution to \(T\) by zero and divide it into \(r=\lceil 100(1+Cn)^2T^2\sqrt k\rceil\) equal intervals of length \(s=T/r\). Replace the Hamiltonian by its average on each interval. The true and averaged propagators both differ from identity minus \(\mathrm i\) times the integrated Hamiltonian by at most \((Cns)^2/2\). This follows by iterating the integral equation once and using unitarity in the remainder. The product error is at most \((CnT)^2/r\).

The averages belong to an operator-norm ball of radius \(Cn\) in a real vector space of dimension \(b\le 1+3n+9\binom n2\) by the Pauli expansion. Take a net of mesh \(\eta=1/(100 T\sqrt k)\) inside the ball. A maximal separated set has at most \((1+2Cn/\eta)^b\) elements by comparing volumes of disjoint open balls of radius \(\eta/2\) with the enclosing ball. Replacing the averages by net points costs at most \(T\eta\) by integrating the difference of propagators. Thus at most \(M=(1+2Cn/\eta)^{br}\) products cover all final unitaries to error \(1/(50\sqrt k)\).

Query the same sample \(k\) times on fresh zero states. Accept on the linear span of the \(k\)-fold tensor powers of the net outputs. An admissible sample has one-copy overlap in absolute value at least \(1-1/(5000k)\) with some net output by the squared-distance identity. Acceptance is at least \((1-1/(5000k))^{2k}\ge 1-1/2500\). The test has no efficiency constraint. Approximating the fixed projection to small constant accuracy suffices.

For Haar, let \(\rho=\mathbb E_\psi[|\psi\rangle\langle\psi|^{\otimes k}]\) for a uniform unit vector in dimension \(D\). Then
\[
 \operatorname{tr}(\rho^2)=\mathbb E_\psi|\psi_1|^{2k}
 = \frac{k!}{D(D+1)\cdots(D+k-1)}.
\]
The first equality follows by fixing one of two independent vectors using invariance. For the second, an isotropic standard complex Gaussian vector has independent radius and uniform direction, and the squared moduli of its coordinates are independent mean-one exponentials. The \(k\)-th moments of the first squared modulus and of the sum are \(k!\) and \(D(D+1)\cdots(D+k-1)\), respectively, by expanding the moment generating functions \((1-t)^{-1}\) and \((1-t)^{-D}\). Their ratio proves the identity. By the Hilbert–Schmidt inequality Haar acceptance is at most \(\sqrt{M k!/D^k}\). It tends to zero because \(\log M=O(n^4 T^2\sqrt k\log n)=o(nk)\) and \(\log(k!)=o(nk)\).

In particular, for \(k=\lfloor n^{\delta/2}\rfloor\) with any fixed \(\delta>12\), every fixed polylogarithmic time bound fails. This argument gives no such exclusion for small \(\delta\) or for efficient distinguishers. It does not impose a lower bound of order \(n^\delta\).
