# A0 second-order response predictor

Research only. This module reads a supplied host trajectory and propagates its first two Taylor coefficients. It does not evolve the host, load engine code, qualify a host, or score transfer. No qualified trajectory is bundled. A trusted external approval of the manifest digest is essential. The checks enforce consistency with the supplied qualification record, not its scientific truth.

## Source and update

- [RingKit v9](https://drive.google.com/file/d/1BUeUPaEQenvWeSmwJxEJcFbuHKXUSh2h/view), archive SHA256 08937f542c97372ace9e6f6de61879bdbd310d74d65c334589bcaacac9e59b11. The run_hb2.py manifest entry is e01f548c75dc54e8a2500a369034dd9eb296895c22e439aea89b45ad2f0cf7e7.
- [Pinned evo.py](https://github.com/miahpenn/0-Cosmos-engine/blob/6dcecfecef4394f016459062456e2d6d01a19338/research/q3a_dry_control/pinned/evo.py), SHA256 96bf3bbf104f34a4739820f30a01c7330944f008654256577930b60f4934824c.
- Expand x(a)=x0+a x1+a² x2+O(a³). The first force is the Jacobian action. The second adds half the force Hessian on x1 twice. Both use the saved raw S,D fields, including the D background.
- At launch the baseline cache stays intact. Add the force difference evaluated at the full-step launch momentum. The packet arms must implement this same convention, especially if tails intersect damping or the velocity-dependent ghost. Replacing the whole baseline cache changes A0. No automatic truncation of packet tails.
- Each later step uses w=p+h cached/2, q'=q+h w, cached'=force(base',q',w), p'=w+h cached'/2 for both orders. At launch and after drift the velocity operand differs. The outgoing D ghost uses the actual force-call velocity, even though the source comment says integer time. Use W=1.8995 for the ghost, independently of any fitted host line. Both orders have odd r-field reflection at the origin, zero perturbation of the fixed exterior S value, and either a fixed or outgoing D boundary. The clipped sponge acts on both momenta.
- This differentiates real arithmetic at stored host states. It provides no interval certificate for floating point, omitted O(a⁴) even terms, or a changed host.

## Proposed input contract for Wright

Call `predictor.predict(directory, approved_manifest_sha256)` with Python 3.13 and NumPy. No launch or run command is installed. All digests are lowercase SHA256 of exact file bytes. The manifest is a new proposed interchange format. Existing drafts alone are insufficient.

Supply manifest.json with these fields.

| Key | Meaning |
| --- | --- |
| schema | a0-response-1 |
| v9, evo | Exact archive and source digests above |
| dr, dt | 0.05, 0.025 |
| onset, boundary | Qualified clipped ramp onset and either outgoing_d or fixed |
| start_tick, ticks | Absolute integer launch tick and boundary count including both ends |
| launch | add_full_velocity_force_difference |
| amplitude | Positive scale, e.g. 0.006 for a unit-amplitude seed |
| orientation | +1 or -1 for directed crossings |
| brackets | Increasing absolute left ticks of preselected host returns |
| incident_reference | Optional positive planning energy, never inferred from a live flux |
| qualification_sha256 | Digest of qualification.json |
| trajectory_sha256, seed_sha256, clock_sha256, profile_sha256, metric_sha256 | Individual digests of the five NPY files below |

Qualification JSON repeats trajectory_sha256, v9, evo, onset, boundary, start_tick, ticks, dr, dt, clock_sha256 and orientation. Require status QUALIFIED and Q1 through Q6 each PASS, with Q3 representing both checks. The issuer must verify full coverage through all chosen returns and consistency with the actual trajectory. Supply one package per ruler.

Use little-endian float64, C-order NPY v1. No pickle.

- trajectory.npy [ticks,4,2400] contains synchronized S,D,P_S,P_D every native boundary from launch through the last bracket. Use raw D. Budget 76,800 bytes per boundary plus the header. The smaller face neighbourhoods and Q3 halo cannot substitute for a full grid. The reader streams this file.
- seed.npy [2,2400] contains the unit packet perturbation in raw D,P_D coordinates, including any regular image. Convert radial u and its full-step velocity by dividing by r before export. No S seed or quadratic seed is assumed.
- clock.npy and profile.npy [2400] are frozen linear projection rows with quadrature and normalization already included. Apply each row to S and P_S. The profile row defines the single coherent mode being scored.
- metric.npy [2,2] is the frozen positive definite quadratic energy metric on the mode position and momentum. This is an explicit modeling choice. A nonlinear projected observable requires its own gradient and Hessian.

## Reading the result

Return brackets must contain a strictly monotone directed Hermite crossing in their open interior. Shared-tick roots require a separate endpoint convention. For clock z(t,a), the shifts are t1=−z1/z0' and t2=−(z2+t1 z1'+t1² z0''/2)/z0'. The same shifts act on the profile and its derivative. Times are in toy units. The bracket check only tests the truncated shift. If local_bracket is false the matched extrapolation is diagnostic only and no budget comparison is produced.

For E=½ yᵀMy the signed even excess is a²(½ y1ᵀMy1+y0ᵀMy2). Each return includes both terms at common time and matched phase. Planning uses the draft 0.07/0.04/0.10/0.04 percentage-point split and the illustrative 1.4e−5 closure cost. These are conditional scales. No denominator is certified here. A donor verdict also needs actual signed work, both fluxes, mixed storage, residual S, timing and error bounds. An even gain alone cannot identify the donor.

## Verification scope

The standalone unittest module uses manufactured data only. A roots-of-unity coefficient check of the cubic polynomial through two cached steps tests both boundaries, damping and the centre. Separate checks cover sponge profiles, timing, signed cross terms, planning arithmetic, data rejection and the streaming reader. Temporary synthetic qualification flags only exercise the parser. They have no scientific standing.
