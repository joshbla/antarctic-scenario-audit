# How much history should supply the opening rate?

**Decision.** Keep the window open. Using about 10 Myr instead of about 3 Myr reduces the baseline error on both sides of the [survey split](surveys.md). The saving fails the [disagreement test](../models/windows.md) in at least one direction for each system. There is no independent win here.

## One forecast date on two neighbouring systems

**Calculation.** Use the [DeMets inputs](../../data/SOURCES.md#marine-relative-motion) and [reproduction commands](../../README.md#reproduce-the-fault-and-opening-resolution-checks). Both systems yield 5n.1 (9.786 Ma), with 5An.2 (12.474 Ma) and 6no (19.535 Ma) as earlier observations. Forecast the fitted opening distance at 1n (0.773 Ma), 9.013 Myr later. There are just two training groups per pair. Each predicts the other group's target. Positive savings favour the longer window. Gaps are absolute differences between groups. Units are km.

| Pair with Antarctica | Saving A→B | Saving B→A | Short forecast gap | Long forecast gap | Target gap |
|---|---:|---:|---:|---:|---:|
| Somalia | 2.04 | 1.61 | 2.40 | 1.97 | 0.44 |
| Lwandle | 6.09 | 14.08 | 11.96 | 3.98 | 0.65 |

**Sensitivity.** Removing near duplicates leaves short forecast gaps of 2.88 and 11.96 km. Turning the assumed opening direction 10° west gives savings of 10.51 and 4.81 km for Somalia and 6.81 and 17.27 for Lwandle. Turning it 10° east gives 0.34 and −6.38 km for Somalia and loses coverage for Lwandle.

**Inference.** On Somalia the two baseline predictions within each survey group differ by just 2.04 and 1.61 km. Even perfect target measurements cannot give larger savings than these differences without changing the inputs. On Lwandle the longer history cuts between-group disagreement substantially, but the gain depends on which group supplies the input. The [earlier noise checks](surveys.md#measurement-error-controls) illustrate why survey disagreement alone cannot establish the cause. The inputs share interpretation and chronology.

## Could the Atlantic supply other surveys?

**Observed.** The [MGDS files](../../data/SOURCES.md#atlantic-surveys) have reversal labels and shorthand cruise identifiers. For the same three training labels and target as above:

| System | All reversal rows | Training identifiers | Target identifiers | Shared | Target rows on other identifiers |
|---|---:|---:|---:|---:|---:|
| Eurasia–North America | 11,554 | 566 | 397 | 208 | 358 |
| Nubia–North America | 10,769 | 663 | 49 | 8 | 237 |
| Nubia–South America | 6,952 | 165 | 90 | 15 | 346 |

**Inference.** Each has potential alternatives by label. A shorthand code can cover many observations and differing codes can refer to a common track. All three histories are already [exposed](eligibility.md#atlantic-follow-up-exposure-before-any-pick-fits) and none supplies a separate Antarctic test. Stop here without inspecting coordinates or fitting rotations.

**Reproduce counts.** From the research download saved as `data/raw/atlantic.tar`:

```python
import gzip, tarfile
with tarfile.open('data/raw/atlantic.tar') as archive:
    for member in archive:
        if member.name.endswith('.gz'):
            lines = gzip.decompress(archive.extractfile(member).read()).splitlines()
            rows = [r for r in map(bytes.split, lines) if r[1:2] == [b'MagRev'] and r[0].isdigit()]
            train = {r[7] for r in rows if r[9] in (b'5n.1', b'5An.2', b'6no')}
            test = [r[7] for r in rows if r[9] == b'1n']
            print(member.name, len(rows), len(train), len(set(test)), len(train.intersection(test)),
                  sum(k not in train for k in test))
```
