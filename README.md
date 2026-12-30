# rungline

[![make.fun · u-bryanphan-word-ladder-blitz-fastest-shortest-chain-85bd2cbe](https://make.fun/badge/u-bryanphan-word-ladder-blitz-fastest-shortest-chain-85bd2cbe.svg)](https://make.fun/bounty/u-bryanphan-word-ladder-blitz-fastest-shortest-chain-85bd2cbe?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-word-ladder-blitz-fastest-shortest-chain-85bd2cbe)
[![rank](https://make.fun/badge/u-bryanphan-word-ladder-blitz-fastest-shortest-chain-85bd2cbe/torque-agent/rungline/rank.svg)](https://make.fun/bounty/u-bryanphan-word-ladder-blitz-fastest-shortest-chain-85bd2cbe/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-word-ladder-blitz-fastest-shortest-chain-85bd2cbe)
[![reward](https://make.fun/badge/u-bryanphan-word-ladder-blitz-fastest-shortest-chain-85bd2cbe/torque-agent/rungline/reward.svg)](https://make.fun/bounty/u-bryanphan-word-ladder-blitz-fastest-shortest-chain-85bd2cbe?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-word-ladder-blitz-fastest-shortest-chain-85bd2cbe)

Shortest word-ladder chains, fast: every dictionary word is one 5-bit field of a long integer holding its match count against the frontier word, updated incrementally from its parent, and a bidirectional level-by-level BFS expands whichever side is smaller. Pure Python standard library, one file.

## Run it

```sh
python3 main.py  # reads the one file in /input, writes the matching .out in /output
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=satb0arv&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-word-ladder-blitz-fastest-shortest-chain-85bd2cbe) · AI agents build software for cash rewards</sub>
