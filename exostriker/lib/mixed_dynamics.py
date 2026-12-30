"""Map GUI planet slots to the native mixed-orbit selection."""
import numpy as np


def dynamical_mask(session, slots=None):
    """Return interacting flags in active-slot order, or None for a pure model."""
    mixed = getattr(session, 'mixed_fit', {0: [False]})
    if not getattr(session, 'mod_dynamical', False) or not bool(np.asarray(mixed[0]).item()):
        return None
    if slots is None:
        slots = np.flatnonzero(session.use_planet)
    try:
        flags = np.asarray([mixed[1][slot] for slot in slots])
    except (KeyError, IndexError, TypeError) as error:
        raise ValueError('Mixed dynamics needs a flag for every active planet slot.') from error
    if not np.all(np.isin(flags, [0, 1])):
        raise ValueError('Mixed dynamics requires a boolean flag for each active planet.')
    return flags.astype(bool)


def native_mode(dynamic, flags=None):
    """Encode mixed flags without changing the existing native call signatures.

    Modes 0/1 retain pure Keplerian/N-body behavior. Higher modes contain a
    bit mask in the caller's planet order; period sorting must also sort flags.
    """
    if not dynamic:
        return 0
    if flags is None:
        return 1
    flags = np.asarray(flags)
    if flags.ndim != 1 or len(flags) > 9 or not np.all(np.isin(flags, [0, 1])):
        raise ValueError('Supply up to nine boolean dynamical flags.')
    return 2 + sum(int(flag) << index for index, flag in enumerate(flags))
