# Test record and correction

The [original local note](forecast-original.txt) preserves the integer targets written before the additional integrations. Its displayed formula contains a transcription error. The numerator printed as 388 should be **1552**, since $(97/16)/(225/256)=1552/225$. The literal misprint gives one eighth of the intended value of $p_*$ and does not reproduce the table. The six integers in the original table were computed with the correct ratio and have not changed.

The exploratory grid had already been integrated. We inspected its small-slope fit and then selected the three adjacent integer brackets. The action estimate and extrapolation from that grid suggested the same brackets. These are local follow-up tests. There was no externally timestamped preregistration. The code checks each bracket by the exact rational square of $p_*$ and compares its signs with the full period intervals.

| Inner masses | Third mass | Predicted lower p | Predicted upper p |
|---|---:|---:|---:|
| 3, 1 | 2 | 217 | 218 |
| 3, 2 | 1 | 2717 | 2718 |
| 2, 1 | 3 | 978 | 979 |

At lower p the target sign of $T_- - T_+$ is positive. At upper p it is negative. The target sign of $k_+ - k_-$ is positive in both cases. The comparison with a Taylor truncation of the normalized period was added retrospectively. See [the derivation](clock.md) and [the results](results.json).
