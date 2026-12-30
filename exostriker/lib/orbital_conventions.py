"""Persist phase conventions and the shared-inclination reference planet."""
import numpy as np


def resolve_jacobi(session):
    """Freeze historical auto selection before fitted observables can change."""
    convention = getattr(session, 'native_jacobi_convention', 'auto')
    if convention == 'auto':
        kinds = getattr(session, 'type_fit', {})
        convention = 'ttvfast' if kinds.get('Transit') or kinds.get('TTV') else 'standard'
        session.native_jacobi_convention = convention
    if convention not in ('standard', 'ttvfast'):
        raise ValueError('native_jacobi_convention must be standard or ttvfast.')
    return convention


def reference_slot(session):
    """Retain an explicit reference; new coplanar systems start with the innermost."""
    slots = list(np.flatnonzero(getattr(session, 'use_planet', [])))
    if not slots:
        return None
    reference = getattr(session, 'coplanar_reference_planet', None)
    if reference not in slots:
        reference = min(slots, key=lambda slot: session.P[slot])
    return int(reference)


def reference_index(session, slots=None):
    """Return the reference's position in a packed active-planet vector."""
    if slots is None:
        slots = list(np.flatnonzero(getattr(session, 'use_planet', [])))
    return list(slots).index(reference_slot(session)) if len(slots) else 0


def ensure_settings(session):
    """Store convention choices independently of optimizer and display order."""
    resolve_jacobi(session)
    if getattr(session, 'copl_incl', False) and any(session.use_planet):
        session.coplanar_reference_planet = reference_slot(session)


def migrate_loaded(session):
    """Preserve old sessions' resolved Jacobi and coplanar reference choices."""
    resolve_jacobi(session)
    if not getattr(session, 'orbital_conventions_version', 0):
        kinds = getattr(session, 'type_fit', {})
        if kinds.get('TTV') and not kinds.get('RV') and not kinds.get('Transit'):
            session.epoch = session.ttv_times[0]
        session.orbital_conventions_version = 1
    if 'coplanar_reference_planet' not in session.__dict__:
        slots = list(np.flatnonzero(getattr(session, 'use_planet', [])))
        native = getattr(session, 'likelihood_backend_used', None) == 'native'
        if slots and getattr(session, 'copl_incl', False) and native:
            session.coplanar_reference_planet = int(slots[0])
        else:
            session.coplanar_reference_planet = None
