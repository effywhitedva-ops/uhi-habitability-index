"""Runtime patch of simulate_planet_v6 to also return rocky latents.

Why a patch rather than an edit of the clone: the official file must stay
untouched. We exec a copy of the official source with a few lines appended
just before `return out`, so the physics and the RNG sequence stay identical
and we can later condition on rpR, mpR and age. A test checks that official
summaries still match the released CSV bit-for-bit.
"""
import inspect
import numpy as np


# Appended inside the official function, at the official indentation.
# rocky latents exist only when cfg['branches'] is True (the production path).
_CAPTURE = """
    # --- capture block (debilidades_ija; not in the official source) ---
    # Always store the rocky score vector for ranking, even if P_alive is 0, so
    # a post-measurement planet that was previously dead can re-enter a list.
    if "rocky" in out:
        out["rocky"]["_draws"] = out["rocky"].get("_draws", None)
        if out["rocky"].get("_draws") is None:
            # Official code skips _draws when P_alive == 0; rebuild from the
            # local 'uR' / zero vector if the branch was computed.
            try:
                out["rocky"]["_draws"] = uR.astype(np.float32)
            except NameError:
                out["rocky"]["_draws"] = np.zeros(n, dtype=np.float32)
        try:
            out["rocky"]["_latents"] = dict(
                rpR=np.asarray(rpR, dtype=np.float32),
                mpR=np.asarray(mpR, dtype=np.float32),
                age=np.asarray(age, dtype=np.float32),
                evid=str(evid),
            )
        except NameError:
            out["rocky"]["_latents"] = None
"""


def patched_simulate(v6):
    """Return a simulate_planet_v6 that also stores _latents on the rocky branch."""
    src = inspect.getsource(v6.simulate_planet_v6)
    # Drop the def line's leading indentation if present; exec in module globals.
    if "\n    return out\n" not in src and not src.rstrip().endswith("return out"):
        raise RuntimeError("official simulate_planet_v6 no longer ends in 'return out'; refuse to patch blindly")
    # Insert the capture block immediately before the final return.
    # Only replace the last occurrence.
    idx = src.rfind("    return out")
    if idx < 0:
        raise RuntimeError("could not find the official 'return out'")
    new_src = src[:idx] + _CAPTURE + "\n    return out" + src[idx + len("    return out"):]
    # Execute in the official module's namespace so helpers resolve.
    ns = v6.__dict__.copy()
    exec(compile(new_src, "<simulate_planet_v6_capture>", "exec"), ns)
    return ns["simulate_planet_v6"]
