"""Mouse phase adjustment without changing the fitted orbital elements."""
from PyQt6 import QtCore


class PhaseDragFilter(QtCore.QObject):
    """Use Shift + left drag for phase, preserving ordinary plot pan/zoom."""

    def __init__(self, widget, slider, enabled):
        super().__init__(widget)
        self.slider = slider
        self.enabled = enabled
        self.start = None
        self.viewport = widget.viewport()
        self.viewport.installEventFilter(self)

    def eventFilter(self, watched, event):
        kind = event.type()
        if kind == QtCore.QEvent.Type.MouseButtonPress:
            if (self.enabled()
                    and event.button() == QtCore.Qt.MouseButton.LeftButton
                    and event.modifiers() & QtCore.Qt.KeyboardModifier.ShiftModifier):
                self.start = (event.position().x(), self.slider.value())
                return True
        elif kind == QtCore.QEvent.Type.MouseMove and self.start is not None:
            # Apply on release so moving the mouse does not repeatedly evaluate
            # an expensive dynamical model or disturb the active gesture.
            return True
        elif kind == QtCore.QEvent.Type.MouseButtonRelease and self.start is not None:
            start_x, start_phase = self.start
            self.start = None
            displacement = (event.position().x() - start_x) / max(1, self.viewport.width())
            value = round(start_phase - displacement * 100.) % 100
            self.slider.setValue(value)
            return True
        return super().eventFilter(watched, event)
