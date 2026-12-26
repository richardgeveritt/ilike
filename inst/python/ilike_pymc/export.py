"""A built PyMC model as a plain description (see __init__).

The description is a dictionary:

  variables       the random variables in order of creation: name, distribution
                  (the class of PyMC's operation), label (PyMC's own name for
                  it), shape, parameters (nodes), and for an observed one its
                  value (a constant); for an LKJCholeskyCov the parameter is eta,
                  and scales is the distribution of the standard deviations
                  (distribution, label and parameters); for a mixture the first
                  parameter is the weights, and components lists for each
                  distribution its name, label, number of values (vector: whether
                  it is of vectors), and the parameters after the weights that are
                  its own (from, to); ordered is given for a vector kept in
                  increasing order by its transform (positive: true or false);
                  truncation is given for a truncated distribution, whose
                  distribution, label and parameters are those before it was
                  cut: lower and upper (nodes), and mass, a constant, the log
                  of the probability between them (None if it depends on
                  random variables)
  deterministics  name -> node
  potentials      name -> node (terms added to the log density, summed over the node's elements)
  order           the names of all three, in order of creation
  constants       the values that depend on no random variable, each with its
                  name (or None), shape, integer (true or false) and values
                  (flat, last index fastest; "inf", "-inf" and "nan" as texts,
                  which JSON has no numbers for)
  nodes           the expressions: a table, so that a shared part is written once
  scans           the loops of pytensor.scan: for each its states, with start
                  (how many values come before the first step), initial (the
                  node of these, or None), value (the node of its value at one
                  step), and constant (its values, start included, if they
                  depend on no random variable; the nodes are then None)

A node has a kind and a shape, and by kind:

  constant    constant (a position in constants)
  variable    name (of a random variable or a deterministic)
  function    function (of the elements), inputs (nodes, broadcast)
  axes        input, order: for each axis, the input's axis or None (a new one)
  index       input, entries: for each of the input's axes ["at", position],
              ["slice", start, step], ["array", constant] or ["computed", node]
              (a position that depends on random variables)
  product     inputs: two matrices
  sum         input, axes
  softmax     input, axes (log_softmax the same)
  inverse     input: a matrix
  solve       inputs: a matrix, and a vector or a matrix
  cholesky    input: a covariance matrix, of which this is the lower triangular factor
  diagonal    input: the vector on the diagonal of a matrix of zeros
  on_diagonal input: the matrix whose diagonal this vector is
  stack       inputs: numbers put together as a vector
  join        inputs, axis
  broadcast   input
  reshape     input
  unpacked    input: the lower triangle, row by row, of a matrix of zeros above it
  scan        scan, state: all the values of a state, those before the first step included
  state       scan, state, back: a state's value so many steps before this one, in a scan's value
  step        the number of the step, in a scan's value
  check       input, inputs: conditions; the input if they are all true, and -inf otherwise
  all         input: conditions, whether all are true
  unknown     operation: one this exporter does not know (an error only if used)

Positions count from 0, as in Python. An expression that depends on no random
variable is computed here, and only its value is described.
"""
import numpy as np
import pymc as pm
import pytensor
import pytensor.tensor as pt
from pytensor.compile.mode import Mode
from pytensor.graph.replace import clone_replace, graph_replace
from pytensor.graph.traversal import io_toposort
from pytensor.raise_op import CheckAndRaise
from pytensor.scan.op import Scan
from pytensor.scan.utils import ScanArgs
from pytensor.tensor.basic import Alloc, AllocEmpty, AllocDiag, ExtractDiag, Join, MakeVector, ScalarFromTensor, TensorFromScalar
from pytensor.tensor.elemwise import DimShuffle, Elemwise
from pytensor.tensor.math import All, Dot, Sum
from pytensor.tensor.random.op import RandomVariable
from pytensor.tensor.random.type import RandomType
from pytensor.tensor.special import LogSoftmax, Softmax
from pytensor.tensor.shape import Reshape, Shape, Shape_i, SpecifyShape
from pytensor.tensor.subtensor import AdvancedIncSubtensor, AdvancedSubtensor, IncSubtensor, Subtensor

from .translate import ConversionError

# operations that return their input's values
SAME = (TensorFromScalar, ScalarFromTensor, SpecifyShape)


LKJ = "_LKJCholeskyCovRV"
MIXTURE = "MixtureRV"
TRUNCATED = "TruncatedRV"


def op_name(op):
    if isinstance(op, Elemwise):
        return type(op.scalar_op).__name__
    core = getattr(op, "core_op", None)      # a Blockwise wraps its operation
    return type(core if core is not None else op).__name__


def is_random(var):
    op = var.owner.op if var.owner is not None else None
    if op is None:
        return False
    if isinstance(op, Scan):      # (one that only reads the model's variables may still be given their generators)
        return op.info.n_untraced_sit_sot > 0
    return isinstance(op, RandomVariable) or any(isinstance(i.type, RandomType) for i in var.owner.inputs)


class Exporter:
    def __init__(self, model):
        self.model = model
        self.random = list(model.free_RVs) + list(model.observed_RVs)
        self.deterministics = list(model.deterministics)
        self.potentials = list(model.potentials)
        self.ordered = {}
        self.named = {v: v.name for v in self.random + self.deterministics}
        self.nodes, self.node_of = [], {}
        self.constants, self.constant_of = [], {}
        self.placeholders = {}      # the variables standing for a scan's step and earlier states -> their nodes
        self.scans, self.scan_of = [], {}      # the scans, and a scan's apply node -> its position, or why it is refused

    # --- values and shapes, computed once for the whole model ---

    def parameters(self, rv):
        op = rv.owner.op
        if type(op).__name__ == LKJ:      # n, eta and the variable of the standard deviations
            _, eta, scales = op.dist_params(rv.owner)
            return [eta] + self.parameters(scales)
        if type(op).__name__ == MIXTURE:      # the weights, and the parameters of each component
            weights, *components = op.dist_params(rv.owner)
            return [weights] + [p for c in components for p in self.parameters(c)]
        if type(op).__name__ == TRUNCATED:      # the parameters before it was cut, and the limits
            if not isinstance(op.base_rv_op, RandomVariable):
                return []
            return list(rv.owner.inputs[2:])
        try:
            return list(op.dist_params(rv.owner))
        except Exception:
            return []      # a distribution of a kind the translator will refuse by name

    # --- loops (pytensor.scan) ---

    def at_stand_ins(self, wanted):
        """The values of expressions with every random variable at a fixed value."""
        cloned = clone_replace(wanted, replace=self.stand_in, rebuild_strict=False) if wanted else []
        cloned = [pt.as_tensor(v) for v in cloned]
        plain = Mode(linker="py", optimizer=None)      # as built: no rewriting, no compiler
        return pytensor.function([], cloned, mode=plain, on_unused_input="ignore")() if cloned else []

    def scan(self, apply):
        """Describe a scan by one step of it: its states' new values, written with the outer variables.

        A sequence is read at the step's number, and the states' earlier values are placeholders.
        """
        op = apply.op
        if op.info.as_while or op.info.n_mit_mot or op.info.n_untraced_sit_sot:
            return "a scan that stops on a condition, draws random numbers, or is itself a gradient"
        args, outer = ScanArgs.from_node(apply, clone=True), ScanArgs.from_node(apply)      # (its own copy of the inner graph)
        if any(isinstance(v.owner.op, Scan) for v in self.above(args.inner_outputs)):
            return "a scan within a scan"
        if any(is_random(v) for v in self.above(args.inner_outputs)):
            return "a scan with a random variable in its step (if it is the model's, give it in non_sequences)"
        s = len(self.scans)
        step = pt.scalar("step", dtype="int64")
        self.placeholders[step] = {"kind": "step"}
        self.stand_in[step] = pt.as_tensor(np.array(0, dtype="int64"))
        replace = {i: o[step] for i, o in zip(args.inner_in_seqs, outer.outer_in_seqs)}
        replace.update(zip(args.inner_in_non_seqs, outer.outer_in_non_seqs))
        states = [(o, r, [-t for t in taps], given, new) for o, r, taps, given, new in zip(
            outer.outer_in_mit_sot + outer.outer_in_sit_sot, outer.outer_out_mit_sot + outer.outer_out_sit_sot,
            op.info.mit_sot_in_slices + op.info.sit_sot_in_slices,
            list(args.inner_in_mit_sot) + [[v] for v in args.inner_in_sit_sot],
            args.inner_out_mit_sot + args.inner_out_sit_sot)]
        out = []
        for j, (start, result, taps, given, new) in enumerate(states):
            top = start.owner
            if top is None or not isinstance(top.op, IncSubtensor) or not isinstance(
                    getattr(top.inputs[0].owner, "op", None), AllocEmpty):
                return "a scan whose first values are given in a way the converter does not know"
            if new.type.ndim > 1:
                return "a scan of matrices"
            initial = top.inputs[1]
            shape = tuple(int(d) for d in self.at_stand_ins([pt.as_tensor(initial).shape])[0])[1:]
            for back, v in zip(taps, given):
                self.placeholders[v] = {"kind": "state", "scan": s, "state": j, "back": back}
                self.stand_in[v] = v.type.filter_variable(pt.as_tensor(np.ones(shape, dtype=v.dtype)), allow_convert=True)
            out.append({"start": max(taps), "initial": initial, "value": new, "result": result})
        for result, new in zip(outer.outer_out_nit_sot, args.inner_out_nit_sot):
            if new.type.ndim > 1:
                return "a scan of matrices"
            out.append({"start": 0, "initial": None, "value": new, "result": result})
        # (the outer variables stay themselves, not copies)
        values = graph_replace([state["value"] for state in out], replace, strict=False)
        for state, value in zip(out, values):
            state["value"] = value
        self.scans.append(out)
        return s

    @staticmethod
    def above(roots):
        """The variables computed on the way to some."""
        reached, stack = set(), list(roots)
        while stack:
            v = stack.pop()
            if v not in reached and v.owner is not None:
                reached.add(v)
                stack.extend(v.owner.inputs)
        return reached

    def fixed_states(self):
        """The states of scans that depend on no random variable: their values are data."""
        random = {(s, j) for s, states in enumerate(self.scans) for j in range(len(states))}

        def is_free(v):
            seen, stack = set(), [v]
            while stack:
                v = stack.pop()
                if v in seen:
                    continue
                seen.add(v)
                place = self.placeholders.get(v)
                if place is not None:
                    if place["kind"] == "state" and (place["scan"], place["state"]) in random:
                        return False
                elif v in self.random or is_random(v):
                    return False
                elif v.owner is not None and v.owner in self.scan_of:
                    s = self.scan_of[v.owner]
                    if not isinstance(s, int) or (s, v.owner.outputs.index(v)) in random:
                        return False
                elif v.owner is not None:
                    stack.extend(v.owner.inputs)
            return True

        # (at first every state is taken to be random: those that read only data leave, then those that read only
        # these. A state that reads itself and data stays unless tried as data)
        changed = True
        while changed:
            changed = False
            for s, j in sorted(random):
                random.discard((s, j))
                state = self.scans[s][j]
                if is_free(state["value"]) and (state["initial"] is None or is_free(state["initial"])):
                    changed = True
                else:
                    random.add((s, j))
        return {(s, j) for s, states in enumerate(self.scans) for j in range(len(states))} - random

    def evaluate(self):
        """Find what depends on a random variable, the values of the rest, and every shape."""
        roots = [p for rv in self.random for p in self.parameters(rv)]
        roots += self.deterministics + self.potentials
        self.depends = {rv: True for rv in self.random}
        self.unnamed = {}      # what depends on a random variable that is not one of the model's, or a scan that is refused -> why
        self.value, self.shape = {}, {}
        found = []

        shapes = self.model.eval_rv_shapes()
        observed = {rv: self.model.rvs_to_values[rv] for rv in self.model.observed_RVs}
        # the random variables stand at a fixed value: only shapes are read from it
        stand_in = {rv: pt.as_tensor(np.full(shapes[rv.name], 1, dtype=rv.dtype)) for rv in self.model.free_RVs}
        stand_in.update({rv: value.astype(rv.dtype) for rv, value in observed.items()})
        self.stand_in = {rv: rv.type.filter_variable(v, allow_convert=True) for rv, v in stand_in.items()}

        # the graph above the roots, stopping at the model's random variables
        reached = set()
        stack = list(roots)
        while stack:
            v = stack.pop()
            if v in reached:
                continue
            reached.add(v)
            if v not in self.depends and v.owner is not None and not is_random(v):
                stack.extend(v.owner.inputs)
                if isinstance(v.owner.op, Scan) and v.owner not in self.scan_of:
                    before = len(self.scans)
                    self.scan_of[v.owner] = self.scan(v.owner)
                    # (the expressions of one step join the graph)
                    new = [e for states in self.scans[before:] for state in states for e in (state["result"], state["value"], state["initial"])
                           if e is not None]
                    stack.extend(new)
                    roots.extend(new)
        for v in self.placeholders:
            self.depends[v] = True
            self.shape[v] = tuple(self.stand_in[v].type.shape)
        fixed = {self.scans[s][j]["result"] for s, j in self.fixed_states()}
        order = io_toposort(self.random, roots)
        for v in reached:
            if v.owner is None and v not in self.depends:
                self.depends[v] = False
                found.append(v)
        for node in order:
            for v in node.outputs:
                if v not in reached or v in self.depends:
                    continue
                inside = [self.unnamed[i] for i in node.inputs if i in self.unnamed]
                refused = self.scan_of.get(node)      # (a scan that cannot be translated may draw random numbers)
                if is_random(v) or inside or isinstance(refused, str):      # (described as unknown: an error only if it is used)
                    self.depends[v] = True
                    self.unnamed[v] = inside[0] if inside else refused if isinstance(refused, str) else (
                        f"a random variable that is not one of the model's named variables ({op_name(v.owner.op)})")
                    self.shape[v] = ()
                    continue
                # (the sizes of a random variable are fixed, whatever its value)
                self.depends[v] = not isinstance(node.op, (Shape, Shape_i)) and any(
                    self.depends.get(i, False) for i in node.inputs) and v not in fixed
                found.append(v)
        found = [v for v in found if hasattr(v.type, "ndim") or hasattr(v.type, "dtype")]
        found = [v for v in found if not isinstance(v.type, RandomType)]

        wanted = [v if not self.depends[v] else pt.as_tensor(v).shape for v in found]
        wanted += list(observed.values())
        results = self.at_stand_ins(wanted)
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
        if self.depends[v] and isinstance(op, Scan):
            return []
        if self.depends[v] and self.checks(op):
            return [i for i in v.owner.inputs if i is v.owner.inputs[0] or self.depends[i]]
        if not self.depends[v]:
            return [v.owner.inputs[0]] if isinstance(op, DimShuffle) and v.name is None else []
        if isinstance(op, (Elemwise, MakeVector)) or op_name(op) in ("Matmul", "Dot", "LogAddExp"):
            return list(v.owner.inputs)
        if isinstance(op, Join):
            return [i for i in v.owner.inputs if i.type.ndim > 0]
        if isinstance(op, (Subtensor, AdvancedSubtensor)):
            return [v.owner.inputs[0]] + [i for i in v.owner.inputs[1:] if self.depends[i]]
        if isinstance(op, AdvancedIncSubtensor):
            return [v.owner.inputs[1]]
        if op_name(op) == "Solve":
            return list(v.owner.inputs)
        return [v.owner.inputs[0]] if v.owner.inputs else []

    def describe(self, v, top):
        shape = self.shape[v]
        if v in self.named and not top and self.depends[v]:
            return self.add(shape, kind="variable", name=self.named[v])
        if v in self.unnamed:
            return self.add(shape, kind="unknown", operation=self.unnamed[v])
        if v in self.placeholders:
            return self.add(shape, **self.placeholders[v])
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
        if name == "LogAddExp":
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
        if isinstance(op, (Softmax, LogSoftmax)):
            axes = range(inputs[0].type.ndim) if op.axis is None else op.axis
            return self.add(shape, kind="softmax" if isinstance(op, Softmax) else "log_softmax", input=self.node_of[inputs[0]], axes=[int(a) for a in axes])
        if name == "MatrixInverse" and inputs[0].type.ndim == 2:
            return self.add(shape, kind="inverse", input=self.node_of[inputs[0]])
        if name == "Cholesky" and inputs[0].type.ndim == 2:
            k = self.add(shape, kind="cholesky", input=self.node_of[inputs[0]])
            return k if getattr(getattr(op, "core_op", op), "lower", True) else self.add(shape, kind="axes", input=k, order=[1, 0])
        if name == "Solve" and inputs[0].type.ndim == 2 and len(shape) == inputs[1].type.ndim <= 2:
            core = getattr(op, "core_op", op)
            # (otherwise only one triangle of the matrix is read)
            if core.assume_a == "gen":
                return self.add(shape, kind="solve", inputs=[self.node_of[i] for i in inputs])
        if isinstance(op, AllocDiag) and op.offset == 0 and inputs[0].type.ndim == 1:
            return self.add(shape, kind="diagonal", input=self.node_of[inputs[0]])
        if isinstance(op, ExtractDiag) and op.offset == 0 and inputs[0].type.ndim == 2:
            return self.add(shape, kind="on_diagonal", input=self.node_of[inputs[0]])
        if isinstance(op, Scan):
            return self.add(shape, kind="scan", scan=self.scan_of[v.owner], state=v.owner.outputs.index(v))
        if isinstance(op, All) and (op.axis is None or len(op.axis) == inputs[0].type.ndim):
            return self.add(shape, kind="all", input=self.node_of[inputs[0]])
        if self.checks(op) and all(self.depends[i] or bool(np.all(self.value[i])) for i in inputs[1:]):
            # a condition on a distribution's parameters, where the density is zero if it is false
            conditions = [self.node_of[i] for i in inputs[1:] if self.depends[i]]
            return self.add(shape, kind="check", input=self.node_of[inputs[0]], inputs=conditions)
        if isinstance(op, CheckAndRaise):
            # a condition on a distribution's parameters, false where PyMC's density is zero
            if all(not self.depends[i] and bool(np.all(self.value[i])) for i in inputs[1:]):
                return self.add(shape, kind="broadcast", input=self.node_of[inputs[0]])
            return self.add(shape, kind="unknown", operation="the log density of a distribution (pm.logp) whose parameters are random")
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
            return self.add(shape, kind="unknown", operation="a slice or a condition, used as an index, that depends on a random variable")
        if isinstance(op, AdvancedIncSubtensor) and self.unpacks(op, inputs, shape):
            return self.add(shape, kind="unpacked", input=self.node_of[inputs[1]])
        if name == "MatrixTranspose":
            return self.add(shape, kind="axes", input=self.node_of[inputs[0]], order=[1, 0])
        return self.add(shape, kind="unknown", operation=name)

    @staticmethod
    def checks(op):
        """Whether an operation checks the parameters of a density, which PyMC replaces by -inf where they are wrong."""
        return isinstance(op, CheckAndRaise) and getattr(op, "can_be_replaced_by_ninf", False)

    def truncation(self, rv, parameters):
        """The log of the probability between the limits of a truncated distribution, if it is a known number."""
        *own, lower, upper = self.parameters(rv)
        found = {"lower": parameters[-2], "upper": parameters[-1], "mass": None}
        if any(self.depends[p] for p in own + [lower, upper]):
            return found
        # (PyMC's density before and after it was cut, at a point where neither is zero)
        a, b = self.value[lower].astype(float), self.value[upper].astype(float)
        whole = rv.owner.op.base_rv_op.make_node(*rv.owner.inputs[:-2]).default_output()
        with np.errstate(invalid="ignore"):
            middle = np.where(np.isfinite(a) & np.isfinite(b), (a + b) / 2, np.where(np.isfinite(a), a + 1, b - 1))
        for point in (middle, np.where(np.isfinite(a), a, b), np.where(np.isfinite(b), b, a), np.where(b > 1, 1, b / 2)):
            x = np.broadcast_to(point, self.shape[rv])
            x = np.floor(x).astype(rv.dtype) if rv.dtype.startswith(("int", "uint")) else x.astype(rv.dtype)
            before, after = (np.asarray(d) for d in self.at_stand_ins([pm.logp(whole, x), pm.logp(rv, x)]))
            if np.all(np.isfinite(before)) and np.all(np.isfinite(after)):
                found["mass"] = self.constant(np.broadcast_to(before - after, self.shape[rv]))
                break
        return found

    def unpacks(self, op, inputs, shape):
        """Whether an assignment to elements puts a vector in the lower triangle of a matrix of zeros."""
        if not op.set_instead_of_inc or len(inputs) != 4 or len(shape) != 2 or shape[0] != shape[1]:
            return False
        if self.depends[inputs[0]] or any(self.depends[i] for i in inputs[2:]) or np.any(self.value[inputs[0]]):
            return False
        return all(np.array_equal(self.value[i], t) for i, t in zip(inputs[2:], np.tril_indices(shape[0])))

    def entries(self, op, inputs):
        """An index as one entry for each axis of the input, or None if its form depends on a random variable."""
        dims = self.shape[inputs[0]]

        def number(k):
            return None if k is None else int(self.value[inputs[1 + k]])

        out = []
        for entry in op.idx_list:
            axis = len(out)
            if isinstance(entry, slice):
                if any(k is not None and self.depends[inputs[1 + k]] for k in (entry.start, entry.stop, entry.step)):
                    return None
                start, _, step = slice(*(number(k) for k in (entry.start, entry.stop, entry.step))).indices(dims[axis])
                out.append(["slice", int(start), int(step)])
                continue
            if not isinstance(entry, int):
                raise ConversionError("this version of PyTensor writes indices in a way the converter does not know.")
            if self.depends[inputs[1 + entry]]:
                if inputs[1 + entry].dtype == "bool":
                    return None
                out.append(["computed", self.node_of[inputs[1 + entry]]])
                continue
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
            order = transform
            if type(transform).__name__ == "ChainedTransform" and len(transform.transform_list) == 2:
                # (PyMC puts the variable's own transform first: the vector is increasing if that is, and
                # positive = True would then be on its scale)
                first, last = transform.transform_list
                if (type(first) is type(default) and type(first).__name__ in ("LogTransform", "LogOddsTransform", "Interval")
                        and type(rv.owner.op).__name__ not in ("TruncatedNormalRV", TRUNCATED) and not getattr(last, "positive", False)):
                    order = last
            if (type(order).__name__ == "Ordered" and order.ascending and rv.type.ndim == 1
                    and getattr(rv.owner.op, "ndim_supp", None) == 0):
                self.ordered[rv.name] = {"positive": bool(order.positive)}
                return
            if type(transform) is not type(default):
                raise ConversionError(
                    f"the transform given to {rv.name} ({type(transform).__name__}) cannot be translated: "
                    "it may restrict the variable's values.")

    def components(self, rv):
        out, k = [], 0
        for c in rv.owner.op.dist_params(rv.owner)[1:]:
            op = c.owner.op
            label, n = getattr(op, "_print_name", None), len(self.parameters(c))
            custom = any(b.__name__.startswith("Custom") for b in type(op).__mro__)
            out.append({"distribution": "CustomDist" if custom else type(op).__name__,
                        "label": "CustomDist" if custom or not label else label[0],
                        "vector": getattr(op, "ndim_supp", 0) > 0, "from": k, "to": k + n})
            k += n
        return out

    def export(self):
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
            if rv.name in self.ordered:
                variables[-1]["ordered"] = self.ordered[rv.name]
            if kind == TRUNCATED and self.parameters(rv):
                base = op.base_rv_op
                label, parameters = getattr(base, "_print_name", None), variables[-1]["parameters"]
                variables[-1].update(distribution=type(base).__name__, label=label[0] if label else type(base).__name__,
                                     parameters=parameters[:-2], truncation=self.truncation(rv, parameters))
            if kind == MIXTURE:
                variables[-1]["components"] = self.components(rv)
            if kind == LKJ:
                scales = op.dist_params(rv.owner)[2].owner.op
                label = getattr(scales, "_print_name", None)
                eta, *parameters = variables[-1]["parameters"]
                variables[-1].update(label="LKJCholeskyCov", parameters=[eta], scales={
                    "distribution": type(scales).__name__, "label": label[0] if label else type(scales).__name__,
                    "parameters": parameters})
        deterministics = {}
        for v in self.deterministics:
            if self.depends[v]:
                deterministics[v.name] = self.node(v, root=True)
            else:
                self.constant(self.value[v], v.name)
        potentials = {v.name: self.node(v, root=True) for v in self.potentials}
        scans = []
        for s, states in enumerate(self.scans):
            scans.append([])
            for state in states:
                known = not self.depends[state["result"]]
                scans[-1].append({
                    "start": state["start"], "shape": list(self.shape[state["result"]]),
                    "initial": None if known or state["initial"] is None else self.node(state["initial"]),
                    "value": None if known else self.node(state["value"]),
                    "constant": self.constant(self.value[state["result"]]) if known else None})
        names = {v["name"] for v in variables} | set(deterministics) | set(potentials)
        return {"pymc": pm.__version__, "order": [n for n in self.model.named_vars if n in names],
                "variables": variables, "deterministics": deterministics, "potentials": potentials,
                "constants": self.constants, "nodes": self.nodes, "scans": scans}


def export_model(model):
    if not isinstance(model, pm.Model):
        raise ConversionError("the object given is not a PyMC model.")
    return Exporter(model).export()
