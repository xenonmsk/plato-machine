# Reading the q4 trajectory

![Barycentric paths from the filled starting circles to the open diamonds](q4.svg)

The filled circles mark simultaneous release from rest. The open diamonds mark the next common stop. The cross is the centre of mass. The three smaller panels isolate the paths at 30% of the main scale. All panels use the same physical units with G = 1 and energy −1.

The curves cover the first half-period. The bodies come into line 34 times during that flight. They then retrace the paths, bringing the total to 68. A visual intersection can represent two visits at different times. Collision exclusion comes from the interval bounds.

The rendering used 8,409 sampled states, including the final stop, and simplified the paths into polylines. With unit-edge binding energy *e*, the conversion to energy −1 multiplies positions by *e*, velocities by 1/√*e* and times by *e*³ᐟ². The illustration is numerical. The samples and renderer are outside this packet.

[Launch](../trials/exploratory/trial-7.json) · [Interval record](../trials/exploratory/proof.json) · [Second flight](../trials/exploratory/flight.txt) · [Results](../results.json) · [Credits](../LICENSE.md)
