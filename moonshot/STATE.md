# Moonshot state (claude/moonshot branch)

Separate from the main-checkout discovery loop. Only files under `moonshot/` are written here.

## Stop rule
Stop when five-hour usage is 85% or higher, or weekly usage is 75% or higher (`python .moonshot-local/usage.py`; local only, never committed).

## Credit routes checked (21 Dec 2026)
| Route | Verdict | Why |
|---|---|---|
| OEIS new terms or sequences | **Do not use** | [OEIS forbids AI-generated submissions](https://oeis.org/wiki/Use_of_AI_for_OEIS_Submissions_is_Forbidden) when the submitter is not the direct, controlling author |
| La Jolla covering designs (LJCR) | Frozen | The database froze on 1 March 2026. The successor coveringrepository.com blocks scripted access through Cloudflare |
| Dan Gordon's [AI Results page](https://dmgordon.org/AI_Results/) | **Open, credits named individuals** | Email the result with a GitHub or paper link. Covers circulant weighing matrices, difference sets, signed difference sets and covering bounds |
| Gordon's CW table, 2,622 open cases at v2.0 | Crowded | kzwrx, GSI and Barbier have released results for most open cases |
| Covering-design bounds | Crowded | Ten or more AI-assisted GitHub repositories were active in December 2026 |
| Gordon's DS table, 102,701 open cases | Hard | The smallest open cases are classic problems: Hadamard 400, 576 and 676, and Paley 243 [3,9,9] |
| AAVSO VSX new variable star | Open, possible | VSX credits the discoverer. Limit: one submission per day, and the submitter must understand the analysis |

## Task queue
1. [ ] Choose the least-crowded credited target. Probe the RDS open list (22 cases) and the SDS open list against the public December 2026 repositories.
2. [ ] Develop the VSX track in parallel if the math targets prove crowded.

## Log
- 21 Dec: set up the worktree and checked the credit routes listed above.
