# Training set size and within-species coverage

Exploratory extension of the length-mix experiment. Written before this run on 1 January 2027. No external preregistration. Earlier results for 19 examples informed the choices.

Primary question — At five and ten examples per species, does sampling across the full length range raise mean balanced accuracy versus a random sample of the same size? Use Flavia with all eight features and Iris with four, each with LDA and 5NN. Report gains, ties and losses across paired splits and the 5th and 95th percentiles of the paired differences. Check both batches separately. The hypothesis is a larger advantage at five than at nineteen. No model selection, significance test or population confidence claim.

Use 5, 10, 15 and 19 training examples per species. Repeat 200 times per seed (1701 and 1702). Within species, permute rows, reserve the first ten for testing, rank the next 38 by length, breaking ties by shuffled order. Fix this test set across training sizes, rules and models. Draw without replacement within each training set.

- Random — simple random sample of the 38.
- Short or long — sample uniformly from only the lower or upper 19 ranks.
- Halves — split the quota equally across halves, assigning the last slot by fair coin within species when odd.
- Spread — equally spaced ranks with a random start per species. For quota m and j from 0 to m−1, take zero-based rank floor((38j + U)/m), U uniform on integers 0…37. Each rank has inclusion probability m/38. Unlike the earlier adjacent-pair draw, the selections share an offset.

Secondary questions — Is spreading better than just balancing the two halves? Can it match random sampling at the next larger size? Are some species worse off on average? For Flavia, repeat with the four shape features only, keeping the original length-based selections. Compare the changes without treating this feature check as another dataset. Use the same pre-processing, duplicate handling and model definitions as the parent experiment.
