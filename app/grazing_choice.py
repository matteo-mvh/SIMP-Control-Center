"""Single response selector bound to two existing numeric seed fields."""
from tkinter import ttk
from model.response_type import NAMES, PAIRS


def grazing_choice(parent, gamma, beta):
    widget = ttk.Combobox(parent, values=NAMES, state="readonly", width=13)

    def refresh(*_):
        try:
            widget.current(PAIRS.index((float(gamma.get()), float(beta.get()))))
        except ValueError:
            widget.set("Choose response")

    def select(_):
        g, b = PAIRS[widget.current()]
        # Keep intermediate states valid for live inspection callbacks.
        if g:
            gamma.set(g)
            beta.set(b)
        else:
            beta.set(b)
            gamma.set(g)

    traces = [(var, var.trace_add("write", refresh)) for var in (gamma, beta)]

    def cleanup(_):
        for var, trace in traces:
            var.trace_remove("write", trace)

    refresh()
    widget.bind("<Destroy>", cleanup)
    widget.bind("<<ComboboxSelected>>", select)
    return widget
