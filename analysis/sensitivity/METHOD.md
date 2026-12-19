# Exploratory follow-up on v1.0

The published examples and prior reviewer concerns were known before these checks. The comparisons below use the two synthetic reference bodies and no new human data. Keep the archived WebAssembly module, numerical targets and original inputs unchanged.

Repeat the four meal and water arms on shared time steps of 300, 150 and 75 seconds, with intervention splits retained. Repeat after removing only the glucose contribution from the initial oral dilution signal. Retain the separate safety ceiling, substrate balances, sodium and other feedback. Compare urine contrasts, absorbed water, glucose, tonicity and filtration. Examine drink volume dependence and matched settings without the prescribed drink. Changes to the shared tick affect rate limits and update times together. These comparisons test implementation sensitivity, not convergence order.

For severe withdrawal use the two published volumes and matched zero loss, both compensation settings, cap at ten minutes versus requested elapsed time, and a no-maintenance sensitivity. Sample before, at and after five and ten minutes and later up to four hours. Compare restarted and fresh endpoints where supported. Record errors explicitly. Cross-check native reference runs with the distributed WebAssembly on the reported endpoints. No tuning or selection by outcome.
