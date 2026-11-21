""" Rotated-coordinate transform helpers shared by the fit input paths.

The ``ushiftp`` transform shifts both rotated coordinates by the same amount so
that the reconstructed total energy moves by ``shift`` keV:

    de = (u0 + v0) / 2 * shift / 1000 / sqrt(2)
    u  = u0 + de
    v  = v0 + de

Expressions are returned as ``(alias, definition)`` pairs, i.e. the input
format of :func:`qpym2.io.staging.read_hist` and ``RDataFrame.Define``.
"""


DEFAULT_INVARS = ('u0', 'v0')
DEFAULT_OUTVARS = ('u', 'v')
USHIFTP = 'ushiftp'


def identity_uvdefs(invars=DEFAULT_INVARS, outvars=DEFAULT_OUTVARS):
    """ Return the (u, v) identity definitions for the given variables.
    """
    u_in, v_in = invars
    u_out, v_out = outvars
    return [(u_out, u_in), (v_out, v_in)]


def ushiftp_uvdefs(shift, invars=DEFAULT_INVARS, outvars=DEFAULT_OUTVARS):
    """ Return the (u, v) definitions for an ``ushiftp`` energy shift.

    Args:
        shift (float): energy shift in keV (0 returns the identity).
        invars (tuple): input (u, v) branch names.
        outvars (tuple): output (u, v) branch names.

    Returns:
        list of (alias, definition) tuples.
    """
    if not shift:
        return identity_uvdefs(invars, outvars)

    u_in, v_in = invars
    u_out, v_out = outvars
    de1 = f'({u_in}+{v_in})/2*{shift/1000}/sqrt(2)'
    return [(u_out, f'{u_in} + {de1}'), (v_out, f'{v_in} + {de1}')]


def uv_defs(shift_val, shift_type=USHIFTP, invars=DEFAULT_INVARS, outvars=DEFAULT_OUTVARS):
    """ Return the (u, v) definitions for a named shift type.

    Args:
        shift_val (float): energy shift in keV.
        shift_type (str): shift type, ``'ushiftp'`` or ``'none'``.
        invars (tuple): input (u, v) branch names.
        outvars (tuple): output (u, v) branch names.

    Returns:
        list of (alias, definition) tuples.
    """
    if shift_type in (None, 'none'):
        return identity_uvdefs(invars, outvars)
    if shift_type == USHIFTP:
        return ushiftp_uvdefs(shift_val, invars, outvars)
    raise NotImplementedError(f"Unsupported shift type: {shift_type}")
