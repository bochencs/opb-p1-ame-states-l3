# Construction and rank certificate

## Field and matrices

For each state let $n=2m$ and write $K=\mathbb F_q[w]/(w^2-d)$. The integer $a+qb$ denotes $a+bw$. The values of $d$ are 2 for $q=5,11,13$ and 3 for $q=7$. Each is a nonsquare, so conjugation is $\overline{a+bw}=a-bw$. Use $B^\dagger=\overline B^T$.

The matrices $A$ in `submission/states.json` generate codes with $G=[I_m\mid A]$. In each construction choose $s$ with $s\bar s=-1$ and put $A=sU$ for a unitary $U$.

### Twisted circulants

Let $T$ have ones on the superdiagonal and $T_{m,1}=\lambda$, with all other entries zero. The twists for $(n,q)=(10,5),(14,7),(18,11),(18,13)$ are respectively 18, 28, 44, 36 in the field encoding above. Each satisfies $\lambda\bar\lambda=1$, so $T^\dagger=T^{-1}$ and $T^m=\lambda I$.

For a sampled invertible $F=\sum_{j=0}^{m-1} f_jT^j$, both $F$ and $F^\dagger$ lie in the same commutative matrix algebra. Set

$$
U=F(F^\dagger)^{-1}.
$$

Commutation gives $UU^\dagger=I$. Since $U$ commutes with $T$, each successive row is the preceding row shifted one place right with its wrapped entry multiplied by $\lambda$. Thus the search only needs to solve $\bar F u^T=f^T$ for the first row $u$ of $U$, where $f$ is the first row of $F$.

### Two cycles of length three

For AME(12,5), take a matrix $B$ made of four independently sampled circulant blocks of order three. Write $H=B-B^\dagger$ and, when $I+H$ is invertible, take

$$
U=(I+H)^{-1}(I-H).
$$

Since $H^\dagger=-H$, the two factors $I\pm H$ are adjoints and commute. This gives $UU^\dagger=I$. The four blocks of $A$ have first rows $(7,3,12)$, $(19,14,13)$, $(3,15,17)$ and $(16,14,1)$ in reading order.

## Exact MDS test

Both constructions give $GG^\dagger=I+AA^\dagger=0$. The identity block gives rank $m$, so the row space is Hermitian self-dual. Any selection of $m$ columns of $G$ has determinant, up to sign, equal to a square minor of $A$: expand along the selected identity columns. The code is MDS precisely when all these restrictions are nonsingular.

The search tests minors in increasing order. Simultaneously cycling the row and column indices preserves vanishing because the corresponding changes are permutations and nonzero scalings. For a twisted circulant, reflecting both indices and transposing preserves the matrix. Complementary minors vanish together by the complementary minor identity and $A^{-1}=-A^\dagger$. These facts reduce the search to orbit representatives. A zero pivot without pivoting already witnesses a singular leading minor.

Independently, `verify.py` computes every inner product of generator rows, then forms every $m$-column restriction of $G$ and performs elimination with row pivoting over $K$. The five checks cover

$$
\binom{10}{5}+\binom{12}{6}+\binom{14}{7}+2\binom{18}{9}=101848
$$

invertible restrictions. This enumeration uses neither symmetry reduction nor the search seeds.

## Stabilizer and reduced states

Map a codeword $a+bw$ to the Pauli exponents $(a\mid b)$ over $\mathbb F_q$. The coefficient of $w$ in the Hermitian product with $c+dw$ is $b\cdot c-a\cdot d$, the negative of the symplectic pairing. Hermitian orthogonality therefore gives commuting generators. Taking each row of $G$ and its multiple by $w$ gives $2m$ independent prime-field generators on $2m$ parties, fixing a pure state after choosing consistent phases.

For any $m$ parties, a codeword supported there vanishes on the complementary $m$ columns. The verified invertibility forces the codeword to be zero. Hence only the identity survives the partial trace in the stabilizer expansion, yielding $I/q^m$. Tracing out further parties proves maximal mixing for every smaller set as well.
