# Can historical changes bound the motion of Antarctica?

## Development test

The [midpoint calculation](turns.md) gives a 220 km minimum departure from continuing modern motion if the Novopangea map is right to 2° at +20 Myr and adjacent 10 Myr rotations differ by at most 9.29°. Does the historical scale survive changes of evidence? Compare with 13.39°, sufficient for an unchanged marker at +10 Myr. Discontinue use as a forecast constraint if a credible history reaches that value **or** the uncertainty cannot be bounded tightly enough. Even below that threshold recompute the kilometre bound. Historical reconstructions use information from both sides of the switch. This tests an assumption after seeing the map, with no forecast skill score.

* Use the relative circuit of [Vaes et al.](../../data/SOURCES.md#paleomagnetic-coverage), with its different Indian Ocean fits, on all 21 original pairs over 0–100 Ma. Match integer ages first. Check the [source knots](../research/india-lineage.md) directly around the fast Indian events, since a supplied 1 Myr grid may miss a brief maximum. Compare with the [broader sample](../research/continental-sample.md) as a separate sensitivity.
* Change chronology alone by remapping time across common chron boundaries. Keep the future clock fixed. Compare with changing the fitted history. Use the full difference between series across all three dates to assess coherent errors. Check what size of time-varying relative rotation error could erase the remaining margin. Constant frame rotations must cancel. Do not treat the series as independent, mix plates across reconstructions to manufacture a maximum, or use their spread as an error bound.

## Calculation

The [implementation](../../src/antarctic_drift/turn_scale.py) first uses the published integer-age CSV. For switches 42–69 Ma at 0.01 Myr spacing, independently interpolate the direct rotations in [Table S1](../../data/SOURCES.md#paleomagnetic-coverage) by shortest arcs. Compose to South Africa using the [circuit](../research/india-lineage.md), taking the younger branch at a tie. For each pair multiply the inverse fixed rotation by the moving rotation. Compare the [two stages](turns.md#calculation) on the table clock. For chronology sensitivity only, map evaluation ages from either alternative clock to table ages by linear interpolation between the 16 [chron ties](../../data/SOURCES.md#marine-relative-motion) in the code. This keeps every path fixed. It approximates a change of timescale, without redating every source fit.

**Frame and correlation check.** Let a second reconstruction multiply the three relative orientations O, Y, E on the left by U₀, U₁, U₂. The first stage F becomes U₁ F U₀⁻¹ and the second H becomes U₂ H U₁⁻¹. Compare with conjugating both original stages by U₁. By invariance and the triangle inequality the change in d(H,F) is at most d(U₀,U₁) + d(U₂,U₁). This vanishes for a common left rotation. A common right rotation cancels in each stage. Arbitrary errors up to δ per orientation give the looser bound 4δ. Neither formula supplies δ.

**Bounding the actual minimum.** Complement the [square root lower bound](turns.md#follow-up-allow-motion-to-change-immediately) with a feasible example. For change limit M and map allowance ε take the rotation W of that construction through only min(g,(M+ε)/2) degrees, where g is the marker gap. With F = √T W the marker moves along the same great circle and misses the continuation by exactly max(0,g−(M+ε)/2). Move T toward F² by at most ε. This gives a feasible end orientation because d(F²,T) ≤ M+ε. The two map allowances can split the adjustment equally by moving both continent rotations toward the required relative fit. The [tests](../../tests/test_turn_scale.py) check the resulting stages directly.

## Follow-up: what do the dated fits alone exclude?

After seeing the results, search for an interpolation across the fast Indian stages that crosses 13.39°. The example below was selected for its large effect. Keep the dates, every direct rotation at its knots and every shortest arc. In six intervals insert one change of speed. At age x between adjacent direct knots a and b use the original arc position at x ± f min(x−a,b−x). Interpolate each side at constant angular speed. Speeds are between 1−f and 1+f times the original on that link. The point stays between the original endpoints, so no backtracking or extra angular length is required.

| Direct link | 67.4 Ma | 77.4 Ma |
|---|---|---|
| Capricorn to Antarctica, North America to NW Africa | + | − |
| Antarctica to Somalia, Eurasia to North America | unchanged | + |

Use f = 0, 0.5 and 0.8. Also insert the [archived C30y fit](../../data/SOURCES.md#marine-relative-motion) before this procedure: transpose the Antarctic-to-Capricorn `ahat` for S1's direction and use the C30n young edge at 66.38 Ma from S1 row 34. The example preserves individual link constraints. Composed orientations at other links' dates can change. Additional marine data, limits on acceleration or correlations between the speeds across links could exclude such histories.
