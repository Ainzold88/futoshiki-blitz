# Chain-Bound Hidden-Single Futoshiki

[![make.fun](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/Ainzold88/futoshiki-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/Ainzold88/futoshiki-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Entry for the make.fun bounty
[Futoshiki Blitz: Fastest Inequality Grid Solver](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989):
batches of up to 32 Futoshiki puzzles (4x4 to 8x8), each with a
unique solution, read from `/input/<id>.in` and written solved to
`/output/<id>.out`.

`main.py` keeps every cell's possible values as a bitmask. Before
searching, each cell's domain is trimmed by its inequality chains:
a cell sitting below a chain of length L cannot hold a value of L
or less, and symmetrically from above. Propagation is queue-driven
— a settled cell removes its value from its row and column, and
each inequality trims the smaller cell below the larger one's
largest remaining value and the larger cell above the smaller one's
smallest, so bounds travel through still-empty cells; a cell is
re-queued only when its smallest or largest value actually moves.
Hidden singles are then read off each row and column with two
mask accumulators (values seen once vs. twice), scanning only the
units whose cells changed since the last pass. Search branches on
the open cell with the fewest values left, scanning the most
inequality-constrained cells first and trying values ascending.

Built with Muse on make.fun — referral code `0wy36rh6`.
