# Discrete-Sampling
Algorithms for sampling from a discrete distribution.

For the following, *N* represents the number of samples requested and *M* represents the size of the probability distribution from which we are sampling. The weights can come in two flavors: PMF, meaning that the weights are normalized but not cumulative, and CMF, meaning that the weights are cumulative.

| Algorithms                   | Weight type | Time Complexity       | Effective When |
| ---------------------------- | ----------- | --------------------- | -------------- |
| Walker-Vose                  | PMF         | *O(N + M)*            | *M <= N*       |
| Gumbel-Max                   | PMF         | *O(NM)*               | *M* small      |
| Monomial Line Search         | CMF         | *O(NM)*               | *M* very small |
| Monomial Binary Search       | CMF         | *O(N log(M))*         | *M >> N*       |
| Carpenter-Clifford-Fearnhead | CMF         | *O(N + M)*            | *M <= N*       |
| Monomial Divide and Conquer  | CMF         | *O(N log(M/N +1))*    | *M >> N*       |

The goal of this repository is to provide the new monomial divide and conquer algorithm.
