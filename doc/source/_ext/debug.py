
def inspect_missing_reference(app, env, node, contnode):
    target = node.get("reftarget")
    print(f"\n--- UNRESOLVED '{target}' ---")
    print("Document:", env.docname)
    print("Source:", node.source)
    print("Line:", node.line)
    print("Attributes:", node.attributes)

    parent = node.parent
    while parent is not None:
        print(
            type(parent).__name__,
            repr(parent.astext()[:200]),
        )
        parent = parent.parent

    return None

def setup(app):
    app.connect("missing-reference", inspect_missing_reference)

    return {
        'version': '0.1',
        "parallel_read_safe": True,
    }
