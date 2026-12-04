"""Check that the type stubs (``.pyi``) match the compiled nanobind bindings.

This is a stubtest-style check that needs no mypy: the binding signatures come from the
``__nb_signature__`` attribute of each bound function and method. For every public name the
test compares the stub and the binding, and fails on a name that is missing on either side.
Parameters are compared by name, kind (positional-only, positional, ``*args``, keyword-only,
``**kwargs``) and presence of a default. A default is compared by value when the stub gives a
literal. Annotations are not compared: the binding signatures use native types such as
``ndarray`` and ``dict``, which the stubs express differently.
"""

import ast
import importlib
import re
from pathlib import Path

import pytest

REPOSITORY = Path(__file__).resolve().parents[1]

STUBS = {
    "obdeect.camera._core": "src/camera/python/obdeect/camera/_core.pyi",
    "obdeect.propagation._core": "src/propagation/python/obdeect/propagation/_core.pyi",
    "obdeect.ray_tracing._core": "src/ray_tracing/python/obdeect/ray_tracing/_core.pyi",
    "obdeect.sources._core": "src/sources/python/obdeect/sources/_core.pyi",
    "obdeect.stream._core": "src/stream/python/obdeect/stream/_core.pyi",
    "obdeect.shower._shower": "src/shower/python/obdeect/shower/_shower.pyi",
}

WILDCARD = object()  # a stub default that is an expression rather than a literal
DEFAULT_PLACEHOLDER = re.compile(r"^\\(\d+)$")


def _split_top_level(text):
    """Split a parameter list at commas that are not inside brackets."""
    parts, depth, current = [], 0, ""
    for char in text:
        if char in "([{":
            depth += 1
        elif char in ")]}":
            depth -= 1
        if char == "," and depth == 0:
            parts.append(current.strip())
            current = ""
        else:
            current += char
    if current.strip():
        parts.append(current.strip())
    return parts


def _binding_overloads(function):
    """Return the parameter lists of all overloads of a nanobind function or method."""
    overloads = []
    for signature, _doc, defaults in function.__nb_signature__:
        head = signature.index("(")
        depth, end = 0, head
        for index in range(head, len(signature)):
            depth += signature[index] in "([{"
            depth -= signature[index] in ")]}"
            if depth == 0:
                end = index
                break
        overloads.append(_binding_parameters(signature[head + 1 : end], defaults or ()))
    return overloads


def _split_name_and_default(token):
    """Split ``name: annotation = default`` at the top-level ``=`` (annotations contain ``=``)."""
    depth = 0
    for index, char in enumerate(token):
        if char in "([{":
            depth += 1
        elif char in ")]}":
            depth -= 1
        elif char == "=" and depth == 0:
            head, default = token[:index], token[index + 1 :]
            break
    else:
        head, default = token, ""
    return head.split(":")[0].strip(), default.strip()


def _binding_parameters(text, defaults):
    params, kind_after_star = [], False
    for token in _split_top_level(text):
        if token == "/":
            params = [("posonly",) + param[1:] for param in params]
            continue
        if token == "*":
            kind_after_star = True
            continue
        name, default_part = _split_name_and_default(token)
        if name.startswith("**"):
            params.append(("kwarg", name[2:], False, None))
            continue
        if name.startswith("*"):
            params.append(("vararg", name[1:], False, None))
            kind_after_star = True
            continue
        has_default = bool(default_part)
        value = WILDCARD
        if has_default:
            placeholder = DEFAULT_PLACEHOLDER.match(default_part)
            value = defaults[int(placeholder.group(1))] if placeholder else WILDCARD
        kind = "kwonly" if kind_after_star else "pos"
        params.append((kind, name, has_default, value))
    return params


def _stub_parameters(node):
    arguments = node.args
    positional = arguments.posonlyargs + arguments.args
    first_default = len(positional) - len(arguments.defaults)
    params = []
    for index, argument in enumerate(positional):
        kind = "posonly" if index < len(arguments.posonlyargs) else "pos"
        default = arguments.defaults[index - first_default] if index >= first_default else None
        params.append(_stub_param(kind, argument.arg, default))
    if arguments.vararg:
        params.append(("vararg", arguments.vararg.arg, False, None))
    for argument, default in zip(arguments.kwonlyargs, arguments.kw_defaults):
        params.append(_stub_param("kwonly", argument.arg, default))
    if arguments.kwarg:
        params.append(("kwarg", arguments.kwarg.arg, False, None))
    return params


def _stub_param(kind, name, default):
    if default is None:
        return (kind, name, False, None)
    try:
        value = ast.literal_eval(default)
    except ValueError:
        value = WILDCARD
    return (kind, name, True, value)


def _drop_self(params):
    return params[1:] if params and params[0][1] == "self" else params


def _same_signature(stub, binding):
    if len(stub) != len(binding):
        return False
    for (s_kind, s_name, s_default, s_value), (b_kind, b_name, b_default, b_value) in zip(
        stub, binding
    ):
        if (s_kind, s_name, s_default) != (b_kind, b_name, b_default):
            return False
        if s_default and s_value is not WILDCARD and s_value != b_value:
            return False
    return True


def _same_overloads(stub_overloads, binding_overloads):
    stub_ok = all(any(_same_signature(s, b) for b in binding_overloads) for s in stub_overloads)
    binding_ok = all(any(_same_signature(s, b) for s in stub_overloads) for b in binding_overloads)
    return stub_ok and binding_ok


def _stub_functions(body):
    """Group the function definitions of a stub body by name (overloads share a name)."""
    functions = {}
    for node in body:
        if isinstance(node, ast.FunctionDef):
            functions.setdefault(node.name, []).append(_drop_self(_stub_parameters(node)))
    return functions


def _stub_members(body):
    """Return the names of the variables and attributes declared in a stub body."""
    names = set()
    for node in body:
        if isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            names.add(node.target.id)
    return names


def _check_callable(qualified, stub_overloads, binding):
    assert hasattr(binding, "__nb_signature__"), f"{qualified}: binding has no nanobind signature"
    binding_overloads = [_drop_self(p) for p in _binding_overloads(binding)]
    assert _same_overloads(stub_overloads, binding_overloads), (
        f"{qualified}: stub signatures {stub_overloads} differ from binding {binding_overloads}"
    )


def _public_binding_names(module):
    return {name for name in dir(module) if not name.startswith("_")}


def _check_module(module_name, stub_path):
    module = importlib.import_module(module_name)
    tree = ast.parse(stub_path.read_text(encoding="utf-8"))
    stub_functions = _stub_functions(tree.body)
    stub_classes = {node.name: node for node in tree.body if isinstance(node, ast.ClassDef)}
    stub_names = set(stub_functions) | set(stub_classes) | _stub_members(tree.body)

    binding_names = _public_binding_names(module)
    assert binding_names - stub_names == set(), f"{module_name}: names missing from the stub"
    assert stub_names - binding_names == set(), f"{module_name}: stub names not in the binding"

    for name, overloads in stub_functions.items():
        _check_callable(f"{module_name}.{name}", overloads, getattr(module, name))
    for name, node in stub_classes.items():
        _check_class(module_name, name, node, getattr(module, name))


def _check_class(module_name, class_name, node, cls):
    qualified = f"{module_name}.{class_name}"
    stub_methods = _stub_functions(node.body)
    stub_attributes = _stub_members(node.body)
    # __new__ is the nanobind allocator; the stubs declare __init__ only.
    binding_methods = {
        name
        for name in dir(cls)
        if name != "__new__" and hasattr(getattr(cls, name), "__nb_signature__")
    }
    binding_attributes = {
        name for name in dir(cls) if not name.startswith("_") and name not in binding_methods
    }
    assert set(stub_methods) == binding_methods, f"{qualified}: method names differ"
    assert stub_attributes == binding_attributes, f"{qualified}: attribute names differ"
    for name, overloads in stub_methods.items():
        _check_callable(f"{qualified}.{name}", overloads, getattr(cls, name))


@pytest.mark.parametrize(("module_name", "stub"), sorted(STUBS.items()))
def test_stub_matches_binding(module_name, stub):
    _check_module(module_name, REPOSITORY / stub)
