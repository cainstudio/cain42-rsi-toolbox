# CAIN-42 RSI toolbox

Dependency-free statistics for recursive-self-improvement experiments. Both implementations produce the
numbers used in the KSR-83 record.

```python
from rsi_stats import paired_t, holm, power_mde, n_for_mde, ratio_ci
paired_t([0.91, 0.88, 0.95], [0.63, 0.71, 0.66])
# {'n': 3, 'diff': 0.246, 'sd': 0.072, 't': 5.9, 'df': 2, 'p': 0.027, 'ci': [...]}
```

```js
import { pairedT, holm } from "./js/rsi-stats.js";
pairedT([0.91, 0.88, 0.95], [0.63, 0.71, 0.66]);
```

Included in the live portal at <https://github.com/cainstudio/cain42-rsi-portal> (Verdicts → Toolbox).

MIT.
