"""Connect Designer's planetary Mix tabs to persistent inclination priors."""

from PyQt6.QtCore import QSignalBlocker

from mix_priors import FAMILIES, ensure_settings


class MixPriorControls:
    """Synchronize prior settings without creating or replacing GUI widgets."""

    def __init__(self, window, session):
        self.window = window
        self.session = session
        for slot in range(9):
            for family in FAMILIES.values():
                checkbox = self.widgets(slot, family.name)[2]
                checkbox.toggled.connect(
                    lambda checked, slot=slot, name=family.name:
                    self.select_family(slot, name, checked))
            for table in (window.param_nr_priors_gui, window.param_jeff_priors_gui):
                table[10 * slot + 5][2].toggled.connect(
                    lambda checked, slot=slot: self.select_existing(slot, checked))
        self.sync()

    def widgets(self, slot, family):
        """Return the minimum, maximum and enable widgets for a planet."""
        prefix = 'mix_' + family + '_'
        suffix = '_' + str(slot + 1)
        return [getattr(self.window, prefix + field + suffix)
                for field in ('min', 'max', 'enabled')]

    def select_family(self, slot, selected, checked):
        """Keep a new inclination prior exclusive with the other families."""
        if not checked:
            return
        for family in FAMILIES.values():
            if family.name != selected:
                self.widgets(slot, family.name)[2].setChecked(False)
        for table in (self.window.param_nr_priors_gui, self.window.param_jeff_priors_gui):
            table[10 * slot + 5][2].setChecked(False)

    def select_existing(self, slot, checked):
        """Clear Mix when the user selects an existing inclination prior."""
        if checked:
            for family in FAMILIES.values():
                self.widgets(slot, family.name)[2].setChecked(False)

    def sync(self):
        """Display saved values, including disabled defaults for older sessions."""
        session = self.session()
        ensure_settings(session)
        for slot in range(9):
            for family in FAMILIES.values():
                lower, upper, checkbox = self.widgets(slot, family.name)
                blockers = [QSignalBlocker(widget) for widget in (lower, upper, checkbox)]
                values = getattr(session, 'i_' + family.name + '_pr')[slot]
                lower.setValue(float(values[0]))
                upper.setValue(float(values[1]))
                checkbox.setChecked(bool(values[2]))
                del blockers

    def read(self):
        """Copy current controls into the session before fitting or saving."""
        session = self.session()
        ensure_settings(session)
        for slot in range(9):
            for family in FAMILIES.values():
                lower, upper, checkbox = self.widgets(slot, family.name)
                values = getattr(session, 'i_' + family.name + '_pr')[slot]
                values[:] = [lower.value(), upper.value(), checkbox.isChecked()]
