"""A built PyMC model as a plain description (see __init__).

The description is a dictionary:

  variables       the random variables in order of creation: name, distribution
                  (the class of PyMC's operation), label (PyMC's own name for
                  it), shape, parameters (nodes), and for an observed one its
                  value (a constant)
  deterministics  name -> node
  order           the names of both, in order of creation
  constants       the values that depend on no random variable, each with its
                  name (or None), shape, integer (true or false) and values
                  (flat, last index fastest; "inf", "-inf" and "nan" as texts,
                  which JSON has no numbers for)
  nodes           the expressions: a table, so that a shared part is written once

A node has a kind and a shape, and by kind:

  constant    constant (a position in constants)
  variable    name (of a random variable or a deterministic)
  function    function (of the elements), inputs (nodes, broadcast)
  axes        input, order: for each axis, the input's axis or None (a new one)
  index       input, entries: for each of the input's axes ["at", position],
              ["slice", start, step] or ["array", constant]
  product     inputs: two matrices
  sum         input, axes
  stack       inputs: numbers put together as a vector
  join        inputs, axis
  broadcast   input
  reshape     input
  unknown     operation: one this exporter does not know (an error only if used)

Positions count from 0, as in Python. An expression that depends on no random
variable is computed here, and only its value is described.
"""
import numpy as np
import pymc as pm
import pytensor
import pytensor.tensor as pt
from pytensor.compile.mode import Mode
from pytensor.graph.replace import clone_replace
from pytensor.graph.traversal import io_toposort
from pytensor.tensor.basic import Alloc, Join, MakeVector, ScalarFromTensor, TensorFromScalar
from pytensor.tensor.elemwise import DimShuffle, Elemwise
from pytensor.tensor.math import Dot, Sum
from pytensor.tensor.random.op import RandomVariable
from pytensor.tensor.random.type import RandomType
from pytensor.tensor.shape import Reshape, Shape, Shape_i, SpecifyShape
from pytensor.tensor.subtensor import AdvancedSubtensor, Subtensor

from .translate import ConversionError

# operations that return their input's values
SAME = (TensorFromScalar, ScalarFromTensor, SpecifyShape)


def op_name(op):
    if isinstance(op, Elemwise):
        return type(op.scalar_op).__name__
    core = getattr(op, "core_op", None)      # a Blockwise wraps its operation
    return type(core if core is not None else op).__name__


def is_random(var):
    op = var.owner.op if var.owner is not None else None
    if op is None:
        return False
    return isinstance(op, RandomVariable) or any(isinstance(i.type, RandomType) for i in var.owner.inputs)


class Exporter:
    def __init__(self, model):
        self.model = model
        self.random = list(model.free_RVs) + list(model.observed_RVs)
        self.deterministics = list(model.deterministics)
        self.named = {v: v.name for v in self.random + self.deterministics}
        self.nodes, self.node_of = [], {}
        self.constants, self.constant_of = [], {}

    # --- values and shapes, computed once for the whole model ---

    def parameters(self, rv):
        op = rv.owner.op
        try:
            return list(op.dist_params(rv.owner))
        except Exception:
            return []      # a distribution of a kind the translator will refuse by name

    def evaluate(self):
        """Find what depends on a random variable, the values of the rest, and every shape."""
        roots = [p for rv in self.random for p in self.parameters(rv)]
        roots += self.deterministics
        self.depends = {rv: True for rv in self.random}
        self.unnamed = {}      # what depends on a random variable that is not one of the model's -> its name
        self.value, self.shape = {}, {}
        found = []

        # the graph above the roots, stopping at the model's random variables
        order = io_toposort(self.random, roots)
        reached = set()
        stack = list(roots)
        while stack:
            v = stack.pop()
            if v in reached:
                continue
            reached.add(v)
            if v not in self.depends and v.owner is not None and not is_random(v):
                stack.extend(v.owner.inputs)
        for v in reached:
            if v.owner is None and v not in self.depends:
                self.depends[v] = False
                found.append(v)
        for node in order:
            for v in node.outputs:
                if v not in reached or v in self.depends:
                    continue
                inside = [self.unnamed[i] for i in node.inputs if i in self.unnamed]
                if is_random(v) or inside:      # (described as unknown: an error only if it is used)
                    self.depends[v] = True
                    self.unnamed[v] = inside[0] if inside else op_name(v.owner.op)
                    self.shape[v] = ()
                    continue
                # (the sizes of a random variable are fixed, whatever its value)
                self.depends[v] = not isinstance(node.op, (Shape, Shape_i)) and any(
                    self.depends.get(i, False) for i in node.inputs)
                found.append(v)
        found = [v for v in found if hasattr(v.type, "ndim") or hasattr(v.type, "dtype")]
        found = [v for v in found if not isinstance(v.type, RandomType)]

        shapes = self.model.eval_rv_shapes()
        observed = {rv: self.model.rvs_to_values[rv] for rv in self.model.observed_RVs}
        # the random variables stand at a fixed value: only shapes are read from it
        stand_in = {rv: pt.as_tensor(np.full(shapes[rv.name], 1, dtype=rv.dtype)) for rv in self.model.free_RVs}
        stand_in.update({rv: value.astype(rv.dtype) for rv, value in observed.items()})
        stand_in = {rv: rv.type.filter_variable(v, allow_convert=True) for rv, v in stand_in.items()}
        wanted = [v if not self.depends[v] else pt.as_tensor(v).shape for v in found]
        wanted += list(observed.values())
        cloned = clone_replace(wanted, replace=stand_in, rebuild_strict=False) if wanted else []
        cloned = [pt.as_tensor(v) for v in cloned]
        plain = Mode(linker="py", optimizer=None)      # as built: no rewriting, no compiler
        results = pytensor.function([], cloned, mode=plain, on_unused_input="ignore")() if cloned else []
        for v, r in zip(found, results):
            if self.depends[v]:
                self.shape[v] = tuple(int(d) for d in r)
            else:
                self.value[v] = np.asarray(r)
                self.shape[v] = self.value[v].shape
        self.observed = {rv: np.asarray(r) for rv, r in zip(observed, results[len(found):])}
        for rv in self.model.free_RVs:
            self.shape[rv] = tuple(int(d) for d in shapes[rv.name])
        for rv, r in self.observed.items():
            self.shape[rv] = r.shape

    # --- the description ---

    def constant(self, value, name=None):
        value = np.asarray(value)
        key = (value.shape, value.dtype.kind in "iub", value.astype(float).tobytes())
        if key not in self.constant_of:
            self.constant_of[key] = len(self.constants)
            integer = value.dtype.kind in "iub"
            self.constants.append({
                "name": name, "shape": list(value.shape), "integer": integer,
                "values": [int(x) if integer else float(x) if np.isfinite(x) else str(x) for x in value.ravel()]})
        k = self.constant_of[key]
        if name is not None and self.constants[k]["name"] is None:
            self.constants[k]["name"] = name
        return k

    def add(self, shape, **node):
        self.nodes.append({"shape": list(shape), **node})
        return len(self.nodes) - 1

    def node(self, var, root=False):
        """The position in the table of an expression (a deterministic's own expression with root)."""
        if not root and var in self.node_of:
            return self.node_of[var]
        stack = [(var, root)]
        while stack:      # without recursion: a series built in a Python loop is deep
            v, top = stack[-1]
            missing = [i for i in self.needs(v, top) if i not in self.node_of]
            if missing:
                stack.extend((i, False) for i in missing)
                continue
            stack.pop()
            k = self.describe(v, top)
            if top:
                return k
            self.node_of[v] = k
        return self.node_of[var]

    def needs(self, v, top):
        """The inputs described before v."""
        if v in self.unnamed:
            return []
        if v in self.named and not top and self.depends[v]:
            return []
        if v.owner is None:
            return []
        op = v.owner.op
        if not self.depends[v]:
            return [v.owner.inputs[0]] if isinstance(op, DimShuffle) and v.name is None else []
        if isinstance(op, (Elemwise, MakeVector)) or op_name(op) in ("Matmul", "Dot"):
            return list(v.owner.inputs)
        if isinstance(op, Join):
            return [i for i in v.owner.inputs if i.type.ndim > 0]
        return [v.owner.inputs[0]] if v.owner.inputs else []

    def describe(self, v, top):
        shape = self.shape[v]
        if v in self.named and not top and self.depends[v]:
            return self.add(shape, kind="variable", name=self.named[v])
        if v in self.unnamed:
            return self.add(shape, kind="unknown",
                            operation=f"a random variable that is not one of the model's named variables ({self.unnamed[v]})")
        op = v.owner.op if v.owner is not None else None
        inputs = v.owner.inputs if v.owner is not None else []
        if isinstance(op, DimShuffle) and (self.depends[v] or v.name is None):
            order = [None if a == "x" else int(a) for a in op.new_order]
            return self.add(shape, kind="axes", input=self.node_of[inputs[0]], order=order)
        if not self.depends[v]:
            return self.add(shape, kind="constant", constant=self.constant(self.value[v], v.name))
        name = op_name(op)
        if isinstance(op, Elemwise):
            if name == "Cast" and v.dtype.startswith(("int", "uint", "bool")) and inputs[0].dtype.startswith("float"):
                return self.add(shape, kind="unknown", operation="a conversion to integers")
            return self.add(shape, kind="function", function=name, inputs=[self.node_of[i] for i in inputs])
        if isinstance(op, SAME) or name == "ViewOp":
            return self.add(shape, kind="broadcast", input=self.node_of[inputs[0]])
        if isinstance(op, Alloc):
            return self.add(shape, kind="broadcast", input=self.node_of[inputs[0]])
        if isinstance(op, Reshape):
            return self.add(shape, kind="reshape", input=self.node_of[inputs[0]])
        if isinstance(op, Dot) or name in ("Dot", "Matmul"):
            if all(i.type.ndim == 2 for i in inputs):
                return self.add(shape, kind="product", inputs=[self.node_of[i] for i in inputs])
        if isinstance(op, Sum):
            axes = range(inputs[0].type.ndim) if op.axis is None else op.axis
            return self.add(shape, kind="sum", input=self.node_of[inputs[0]], axes=[int(a) for a in axes])
        if isinstance(op, MakeVector):
            return self.add(shape, kind="stack", inputs=[self.node_of[i] for i in inputs])
        if isinstance(op, Join):
            axis = inputs[0] if inputs[0].type.ndim == 0 else None
            axis = getattr(op, "axis", None) if axis is None else self.value.get(axis)
            if axis is not None:
                parts = [i for i in inputs if i.type.ndim > 0]
                return self.add(shape, kind="join", inputs=[self.node_of[i] for i in parts],
                                axis=int(axis) % v.type.ndim)
        if isinstance(op, (Subtensor, AdvancedSubtensor)):
            entries = self.entries(op, inputs)
            if entries is not None:
                return self.add(shape, kind="index", input=self.node_of[inputs[0]], entries=entries)
            return self.add(shape, kind="unknown", operation="an index that depends on a random variable")
        if name == "MatrixTranspose":
            return self.add(shape, kind="axes", input=self.node_of[inputs[0]], order=[1, 0])
        return self.add(shape, kind="unknown", operation=name)

    def entries(self, op, inputs):
        """An index as one entry for each axis of the input, or None if it depends on a random variable."""
        if any(self.depends[i] for i in inputs[1:]):
            return None
        dims = self.shape[inputs[0]]

        def number(k):
            return None if k is None else int(self.value[inputs[1 + k]])

        out = []
        for entry in op.idx_list:
            axis = len(out)
            if isinstance(entry, slice):
                start, _, step = slice(*(number(k) for k in (entry.start, entry.stop, entry.step))).indices(dims[axis])
                out.append(["slice", int(start), int(step)])
                continue
            if not isinstance(entry, int):
                raise ConversionError("this version of PyTensor writes indices in a way the converter does not know.")
            value = self.value[inputs[1 + entry]]
            if value.dtype.kind == "b":
                out.extend(["array", self.constant(k)] for k in np.nonzero(value))
            elif value.ndim == 0:
                out.append(["at", int(value) % dims[axis]])
            else:
                out.append(["array", self.constant(np.where(value < 0, value + dims[axis], value))])
        out.extend(["slice", 0, 1] for _ in range(len(dims) - len(out)))
        return out

    def check(self, rv):
        """Refuse what changes a variable's distribution without showing in its operation."""
        from pymc.distributions.transforms import _default_transform
        transform = self.model.rvs_to_transforms.get(rv)
        if transform is not None:
            default = _default_transform(rv.owner.op, rv)
            if type(transform) is not type(default):
                raise ConversionError(
                    f"the transform given to {rv.name} ({type(transform).__name__}) cannot be translated: "
                    "it may restrict the variable's values.")

    def export(self):
        for v in self.model.potentials:
            raise ConversionError(f"pm.Potential ({v.name}) cannot be translated yet.")
        for rv in self.random:
            if type(rv.owner.op).__name__.startswith("PartialObserved"):
                name = rv.name.rsplit("_", 1)[0]
                raise ConversionError(f"the data of {name} have missing values (partly observed variables cannot be translated).")
        for rv in self.model.free_RVs:
            self.check(rv)
        self.evaluate()
        for v in self.model.data_vars:      # the user's names for the data, before the constants are described
            if v in self.value:
                self.constant(self.value[v], v.name)
        variables = []
        for rv in self.random:
            op = rv.owner.op
            kind, label = type(op).__name__, getattr(op, "_print_name", None)
            if any(c.__name__.startswith("Custom") for c in type(op).__mro__):
                kind, label = "CustomDist", None      # whatever name its author gave it
            variables.append({
                "name": rv.name, "distribution": kind, "label": label[0] if label else kind,
                "shape": list(self.shape[rv]),
                "parameters": [self.node(p) for p in self.parameters(rv)],
                "value": self.constant(self.observed[rv]) if rv in self.observed else None})
        deterministics = {}
        for v in self.deterministics:
            if self.depends[v]:
                deterministics[v.name] = self.node(v, root=True)
            else:
                self.constant(self.value[v], v.name)
        names = {v["name"] for v in variables} | set(deterministics)
        return {"pymc": pm.__version__, "order": [n for n in self.model.named_vars if n in names],
                "variables": variables, "deterministics": deterministics,
                "constants": self.constants, "nodes": self.nodes}


def export_model(model):
    if not isinstance(model, pm.Model):
        raise ConversionError("the object given is not a PyMC model.")
    return Exporter(model).export()
