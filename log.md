# Search record

The search uses one fresh `std::mt19937` stream per cell, seeded with 35. Field elements are sampled by reducing the next output modulo $q^2$. Twists are sampled by index from the ascending list of norm-one elements. The scale is the largest encoded element of norm $-1$. Trials include singular denominators.

| Cell | First successful trial | Minor representatives |
|---|---:|---:|
| (10,5) | 2 | 20 |
| (12,5) | 344 | 155 |
| (14,7) | 7 | 154 |
| (18,11) | 192,848 | 1,479 |
| (18,13) | 24,034 | 1,479 |

## Official checks

1. The two warm-ups passed at L2 with raw score 10.
2. Adding the two length-18 states reached L3 with raw score 20.
3. The order-three block search supplied AME(12,5), bringing the raw score to 35. The regenerated submission passed the same check.

## Additional searches

Exploratory runs used cyclic graph cut ranks across the primary and open rows, with 10,000 sampled graphs per row. At length 16 the searches also tested bordered and two-block matrices, group actions of order eight, and unitary rotations with occasional rank-one updates. The best rotation runs left 82 singular complementary-minor pairs for $q=7$ and 58 for $q=8$.

For evaluation matrices $E$, potential coordinate norms must solve $E\operatorname{diag}(v)E^\dagger=0$. The sampled systems had trivial kernel in 20,000 ordinary polynomial, 20,000 one-twist polynomial, 23,500 elliptic-curve and 23,500 Hermitian-curve trials. These are sample counts, not exclusions of entire families.

No additional open group passed. None of the five verified states has an odd predecessor in the target list.
