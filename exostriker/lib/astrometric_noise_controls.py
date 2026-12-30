"""Synchronize Designer noise inputs with the selected astrometry session."""

from functools import partial

from PyQt6.QtCore import QSignalBlocker


FIELDS = (
    ('hip', 'scale', 'lambda', 1.),
    ('hip', 'jitter', 's', 0.),
    ('gaia', 'scale', 'lambda', 1.),
    ('gaia', 'jitter', 's', 0.),
    ('gaia', 'transit', 'sT', 0.),
)


class AstrometricNoiseControls:
    """Store fixed noise values without modifying other astrometric extras."""

    def __init__(self, view, session):
        self.view = view
        self.session = session
        for mission, field, key, default in FIELDS:
            control = getattr(view, f'ast_noise_{mission}_{field}')
            control.valueChanged.connect(partial(self.store, mission, key, default))

    def refresh(self):
        """Restore session values without writing defaults into older sessions."""
        extras = getattr(self.session(), 'ast_extras', None) or {}
        noise = extras.get('noise') or {}
        for mission, field, key, default in FIELDS:
            control = getattr(self.view, f'ast_noise_{mission}_{field}')
            blocker = QSignalBlocker(control)
            control.setValue((noise.get(mission) or {}).get(key, default))
            del blocker

    def store(self, mission, key, default, value):
        """Publish one edited value, preserving all other saved settings."""
        session = self.session()
        extras = dict(getattr(session, 'ast_extras', None) or {})
        noise = dict(extras.get('noise') or {})
        settings = dict(noise.get(mission) or {})
        if value == default:
            settings.pop(key, None)
        else:
            settings[key] = value
        if settings:
            noise[mission] = settings
        else:
            noise.pop(mission, None)

        if noise:
            extras['noise'] = noise
        else:
            extras.pop('noise', None)
        session.ast_extras = extras or None
