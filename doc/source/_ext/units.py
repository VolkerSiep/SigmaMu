from docutils import nodes
from docutils.parsers.rst import roles
from simu import unit_registry
from pint import UndefinedUnitError




class UnitNode(nodes.Inline, nodes.Element):
    pass


def unit_role(name, rawtext, text, lineno, inliner, options=None, content=None):
    try:
        unit = unit_registry.parse_units(text)
    except (UndefinedUnitError, ValueError) as exc:
        message = inliner.reporter.error(
            f"Invalid unit {text!r}: {exc}", line=lineno,
        )
        problematic = inliner.problematic(rawtext, rawtext, message)
        return [problematic], [message]

    node = UnitNode(
        rawtext,
        html=f'<span class="unit">{unit:~H}</span>',
        latex=f"{unit:~Lx}",
        text=f"{unit:~P}",
    )
    return [node], []


def visit_unit(target):
    def _visit(self, node):
        self.body.append(node[target])
        raise nodes.SkipNode
    return _visit


def setup(app):
    app.add_node(
        UnitNode,
        html=(visit_unit("html"), None),
        latex=(visit_unit("latex"), None),
        text=(visit_unit("text"), None),
    )

    app.add_role("unit", unit_role)

    return {
        "version": "0.1",
        "parallel_read_safe": True,
    }
