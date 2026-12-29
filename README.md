# The best linear unbiased estimator of a scale parameter can be negative

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.10740](https://hexagonmath.org/2612.10740).

How widely are measurements of a certain kind spread out? A standard recipe answers this with a weighted sum of
the gaps between the sorted measurements. The answer should be a positive number. In 1992 B. C. Arnold,
N. Balakrishnan and H. N. Nagaraja raised the question in their textbook [1] whether the recipe can ever give a
negative number. The paper in this repository, [paper.tex](paper.tex), shows that it can.

## The recipe

Suppose that we know the shape of a distribution, but not its location and its scale. We take N measurements and
sort them. The best linear unbiased estimator of the scale, BLUE for short, multiplies every gap between two
neighbors in the sorted list by a fixed weight and adds up the results. The weights depend on the shape and on N.
They are chosen such that the result is right on average and varies as little as possible.

For example, let the shape be the exponential distribution and N = 3. Then the weights of the two gaps are 1 and
1/2. The measurements 5, 7 and 13 have the gaps 2 and 6, so the estimate is 2 + 3 = 5.

The estimate can be negative exactly if one of the weights is negative.

## The question and the answer

Are the weights never negative? For many common distributions this was proved by Sarkadi [2] and by Bai, Sarkar
and Wang [3]. In general the answer is no:

- For every N from 3 on there is a mixture of finitely many exponential distributions with a negative weight.
- For every N from 4 on there is a symmetric distribution with a single peak and a negative weight.
- From N = 6 on, a mixture of two exponential distributions is enough.

The numbers 3 and 4 cannot be made smaller.

Take lifetimes as an example. Nine out of ten items live 1 year on average, and one out of ten belongs to a better
kind that lives T years on average. The table shows for several shares of the better kind the smallest whole number T
for which the recipe has a negative weight.

| share of the better kind | N = 6 | 7 | 8 | 9 | 10 | 12 | 15 | 20 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 20 percent | none found | none found | none found | 24 | 18 | 14 | 11 | 9 |
| 10 percent | none found | 40 | 25 | 19 | 15 | 12 | 9 | 7 |
| 5 percent | 50 | 25 | 19 | 15 | 13 | 11 | 9 | 7 |
| 2 percent | 121 | 67 | 47 | 36 | 29 | 15 | 11 | 8 |

## How often does it happen?

In examples like these a negative estimate is extremely rare. For N = 10, a share of 10 percent and T = 50 it happens
about twice in 100,000 samples. But there are strange distributions for which nearly every estimate is negative. The
paper has one with N = 20 and only four different values, where 99.59 percent of the estimates are negative. They are
very close to 0, and the few others are huge, so that the average is right.

## The reason

The weights are chosen such that the weighted sum of the gaps is as close as possible to 1 on average, if the true
scale is 1. In nearly all samples there are no outliers, and these samples fix the first weights. Sometimes there are
two or more outliers. Then two neighboring gaps are huge at the same time, and with the weights from before the sum
would be far too large. A negative weight for the second one of these gaps compensates for this.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes about ten seconds. The last line has to be
CONFIRMED. The program computes the weights for the distributions in [examples.json](examples.json) with fractions,
without rounding, and checks the table and all numbers that are printed in the paper.

    python3 second_check.py

This takes less than a minute. It shares no code with the first program, finds the weights in other ways, and
draws 20,000 samples for the example in which nearly all estimates are negative. Both programs run on GitHub after
every change.

The programs only cover examples. That there are such distributions for every N rests on the proofs, which do not use
the programs. One example with N = 3 needs no program: Section 3 of the paper checks it with six short inequalities.

## Earlier work

- Sarkadi [2] and Bai, Sarkar and Wang [3] proved that the weights are positive if the logarithm of the density is
  concave. Balakrishnan and Papadatos [4] and Burkschat [5] extended this. The common reason in these cases is that
  a large gap makes the other gaps smaller on average.
- Umbach [6] found an exact condition for three measurements and left the question open.
- Burkschat [7] gave an example with negative estimates in a wider model, for several samples of generalized order
  statistics. We know only the summary of that paper. For one complete sample of the distributions that it treats, all
  weights are positive. The paper here has a short proof of this.
- Papadatos [8] wrote in 2010 that the general case was unsolved.

How the work was made is stated in the Acknowledgments of the paper.

1. B. C. Arnold, N. Balakrishnan and H. N. Nagaraja, *A First Course in Order Statistics*, Wiley, 1992, page 174.
2. K. Sarkadi, On an estimator of the scale parameter, *Statistics & Decisions*, Suppl. 2 (1985), 231-236.
3. Z. D. Bai, S. K. Sarkar and W. Wang, [Positivity of the best unbiased L-estimator of the scale parameter with
   complete or selected order statistics from location-scale
   distribution](https://doi.org/10.1016/S0167-7152(96)00071-5), *Statistics & Probability Letters* 32 (1997), 181-188.
4. N. Balakrishnan and N. Papadatos, [The use of spacings in the estimation of a scale
   parameter](https://doi.org/10.1016/S0167-7152(02)00050-0), *Statistics & Probability Letters* 57 (2002), 193-204.
5. M. Burkschat, [Multivariate dependence of spacings of generalized order
   statistics](https://doi.org/10.1016/j.jmva.2008.10.008), *Journal of Multivariate Analysis* 100 (2009), 1093-1106.
6. D. Umbach, [On the positivity of best linear unbiased estimators of scale based on three order
   statistics](https://www.ru.ac.bd/stat/wp-content/uploads/sites/23/2025/05/Vol6s_12.pdf), *International Journal of
   Statistical Sciences* 6 (Special Issue) (2007), 101-107.
7. M. Burkschat, [Linear estimators and predictors based on generalized order statistics from generalized Pareto
   distributions](https://doi.org/10.1080/03610920902746630), *Communications in Statistics - Theory and Methods* 39
   (2010), 311-326.
8. N. Papadatos, [Linear estimation of location and scale parameters using partial
   maxima](https://arxiv.org/abs/1009.1312), *Metrika* 75 (2012), 243-270.

The paper has the full list of references.

## License and citation

Programs: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.
