# Linear interpolation at fixed contour

All three channels use an 8 MeV contour with 64 nodes. Coefficients refer to `D/N` with `q = k*/(10 MeV)`.
The zero-step estimate uses (4c(1.5) − c(3))/3. The 3 (stored) row uses model.json.

| h (keV) | a⁻¹ (MeV) | r (fm) | c₄ (MeV) | c₆ (MeV) |
|---|---:|---:|---:|---:|
| 12 | -33.1140167+2.1051383i | -4.3991652+0.4379369i | -0.0311370+0.0076243i | -0.0045567+0.0042330i |
| 6 | -33.1177492+2.1026236i | -4.4084262+0.4498441i | -0.0288217+0.0094255i | -0.0032693+0.0025721i |
| 3 | -33.1187018+2.1019916i | -4.4107501+0.4528374i | -0.0282364+0.0098826i | -0.0029392+0.0021499i |
| 1.5 | -33.1189214+2.1018325i | -4.4113220+0.4535792i | -0.0280879+0.0099955i | -0.0028568+0.0020439i |
| 0 (estimate) | -33.1189947+2.1017795i | -4.4115126+0.4538265i | -0.0280383+0.0100331i | -0.0028293+0.0020086i |
| 3 (stored) | -33.1187018+2.1019916i | -4.4107501+0.4528374i | -0.0282364+0.0098826i | -0.0029392+0.0021499i |
| Relative shift | 0.00109% | 0.02817% | 0.8315% | 4.917% |

The relative shift is the magnitude of the extrapolated change divided by the stored magnitude.
For a leading h² error the ratio of successive differences approaches 4.

| h (keV) | a⁻¹ | r | c₄ | c₆ |
|---|---:|---:|---:|---:|
| 12 → 6 → 3 | 3.94 | 3.98 | 3.95 | 3.92 |
| 6 → 3 → 1.5 | 4.21 | 4.05 | 3.98 | 3.99 |
