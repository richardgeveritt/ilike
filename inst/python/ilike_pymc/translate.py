"""The ilike language from the description of a PyMC model (see export).

PyMC's operations are on whole arrays and ilike's statements are on elements,
so each expression is written for one element: `element(node, indices)` follows
the indices down through the expression. A statement on a vector or a matrix is
written as a loop when every index can be written in terms of the loop's, and
otherwise one element at a time.

The arguments of a distribution on a whole vector (mvnorm, dirichlet, ...) are
vectors and matrices: `whole(node, indices)` writes one with ilike's own matrix
operations, some of the indices standing for a whole axis, and what these
cannot express is written out as a vector or matrix of elements.
"""
import functools
import itertools
import math
import operator
import re
import unicodedata


class ConversionError(ValueError):
    """The model has something that cannot be translated."""


class NeedsNumber(Exception):
    """An index must be a known number here, not a loop's index."""


class NotWhole(Exception):
    """ilike's operations on whole vectors and matrices cannot write this: it is written by elements."""


class OnlyWhole(ConversionError):
    """A matrix whose elements cannot be written one by one (an inverse)."""


LARGE = 100              # elements of a matrix that is given a node of its own rather than written in place
LONGEST = 1000           # elements written one at a time, or terms of a sum
SHORT = 10               # elements of a vector or matrix of numbers written in place, not as data
LONGEST_TEXT = 20000     # characters in one expression
RESERVED = {"for", "Inf", "true", "false", "model_prior"}

FUNCTIONS = {"Exp": "exp", "Log": "log", "Sqrt": "sqrt", "Abs": "abs", "Sigmoid": "inv_logit", "Log1p": "log1p",
             "Expm1": "expm1", "Sin": "sin", "Cos": "cos", "Tanh": "tanh", "GammaLn": "lgamma",
             "Minimum": "min", "Maximum": "max", "ScalarMinimum": "min", "ScalarMaximum": "max"}

# distributions whose parameters ilike takes as PyMC stores them
SAME_PARAMETERS = {"NormalRV": "norm", "LogNormalRV": "lnorm", "InvGammaRV": "invgamma", "BetaRV": "beta",
                   "WeibullBetaRV": "weibull", "StudentTRV": "t", "HalfStudentTRV": "halft", "CauchyRV": "cauchy",
                   "HalfCauchyRV": "halfcauchy", "LaplaceRV": "laplace", "LogisticRV": "logis",
                   "VonMisesRV": "vonmises", "UniformRV": "unif", "TruncatedNormalRV": "tnorm"}
SAME_PARAMETERS_DISCRETE = {"PoissonRV": "pois", "BernoulliRV": "bern", "BinomialRV": "binom",
                            "NegBinomialRV": "negbinom"}
# distributions on a whole vector: their name, and what each parameter is
WHOLE_VECTOR = {"MvNormalRV": ("mvnorm", "vm"), "MvStudentTRV": ("mvt", "svm"), "DirichletRV": ("dirichlet", "v"),
                "MultinomialRV": ("multinom", "sv")}
DISCRETE = set(SAME_PARAMETERS_DISCRETE) | {"GeometricRV", "CategoricalRV", "MultinomialRV", "DiscreteUniformRV"}
# variables that can be used as an index, since they are never negative (in Python -1 is the last element)
COUNTS = DISCRETE - {"MultinomialRV", "DiscreteUniformRV"}      # (a discrete uniform one if its lower limit is not)
# variables that are positive
POSITIVE = {"HalfNormalRV", "HalfCauchyRV", "HalfStudentTRV", "ExponentialRV", "GammaRV", "InvGammaRV", "LogNormalRV",
            "WeibullBetaRV", "BetaRV", "DirichletRV"}
# distributions of ilike's ordered(D, K)
ORDERED = {"norm", "lnorm", "gamma", "unif", "exp", "tnorm", "beta", "invgamma", "t", "cauchy", "halfnorm", "halfcauchy",
           "halft", "weibull", "laplace", "logis", "flat"}
REAL_LINE = {"NormalRV", "StudentTRV", "CauchyRV", "LaplaceRV", "LogisticRV"}
MIXTURE = "MixtureRV"
LONGEST_MAXIMUM = 50    # elements whose maximum is written out
LONGEST_MIXTURE = 50     # components
LKJ = "_LKJCholeskyCovRV"
LONGEST_CHOLESKY = 6     # (each element of a Cholesky factor computes the ones before it again)
# what is added to a variable in the file to give PyMC's: categories count from 0 in PyMC and from 1 in ilike,
# and a geometric variable is the trials up to the success in PyMC and the failures before it in ilike
SHIFT = {"GeometricRV": 1, "CategoricalRV": -1}

COMPARISONS = {"EQ": ("==", operator.eq), "NEQ": ("!=", operator.ne), "GT": (">", operator.gt), "LT": ("<", operator.lt),
               "GE": (">=", operator.ge), "LE": ("<=", operator.le)}
CONDITIONS = set(COMPARISONS) | {"AND", "OR", "Invert", "IsInf", "IsNan"}

SUM, PRODUCT, MINUS, POWER, ATOM = 1, 2, 3, 4, 5      # how tightly a text binds


def number_text(x):
    if isinstance(x, bool) or isinstance(x, int):
        return str(int(x))
    if math.isinf(x):
        return "Inf" if x > 0 else "-Inf"
    if x == int(x) and abs(x) < 1e15:
        return str(int(x))
    return repr(float(x))      # the shortest text that reads back as the same number


class Text:
    """A piece of an expression: its text, how tightly it binds, and its value if it is a number."""

    def __init__(self, text, binds=ATOM, number=None, unshifted=None):
        if len(text) > LONGEST_TEXT:
            raise ConversionError("an expression of the model is too long to write out for each element.")
        self.text, self.binds, self.number = text, binds, number
        self.unshifted = unshifted      # (text, shift) when this is a variable of the file plus a number

    @staticmethod
    def of(x):
        if isinstance(x, float) and math.isnan(x):
            raise ConversionError("the model's data have missing values (nan).")
        return Text(number_text(x), MINUS if x < 0 else ATOM, x)

    def within(self, binds):
        return self.text if self.binds >= binds else f"({self.text})"


class Index:
    """An index from 1: a known number, or a text (`base` + `offset` when it follows a loop)."""

    def __init__(self, number=None, base=None, offset=0):
        self.number, self.base, self.offset = number, base, offset

    @property
    def text(self):
        if self.number is not None:
            return str(self.number)
        if self.offset == 0:
            return self.base
        return f"{self.base} {'+' if self.offset > 0 else '-'} {abs(self.offset)}"


ONE = Index(number=1)
ROW, COLUMN = Index(base=""), Index(base="")      # a whole axis: a vector's (or a matrix's rows), and a matrix's columns


class Translator:
    def __init__(self, description):
        self.description = description
        self.nodes = list(description["nodes"])
        self.constants = [dict(c, values=[float(v) if isinstance(v, str) else v for v in c["values"]])
                          for c in description["constants"]]
        self.variables = {v["name"]: v for v in description["variables"]}
        self.deterministics = description["deterministics"]
        self.potentials = description["potentials"]
        self.in_place = set()        # deterministics written where they are used
        self.uniform = {}            # a number of values -> the data holding their equal probabilities
        self.places = {}             # the sizes of a matrix written as a vector, and an axis -> the data with its indices
        self.split = {}              # data with infinite values -> the first of the constants they are written with
        self.data = {}               # name in the file -> (shape, values)
        self.constant_names, self.index_names = {}, {}
        self.taken, self.renamed = set(RESERVED), []
        self.names = {}
        for name in description["order"]:
            self.names[name] = self.new_name(name)
        # the names of the user's data are kept free for them
        for c in self.constants:
            c["file_name"] = self.new_name(c["name"]) if c["name"] else None
        self.loops = []
        self.covariances = {}            # an LKJCholeskyCov -> the names of its correlations and standard deviations
        self.same = set()                # deterministics that are one of these
        self.factor_nodes = {}           # the elements of its Cholesky factor -> their statements
        self.normalised, self.beside = [], []      # ordered vectors: (name, length), and those with a flat prior
        self.mixed = []                            # parameters with a mixture for a distribution
        self.matrix_nodes = {}                     # a matrix that has a node of its own in the file -> its name
        self.matrix_lines = []                     # the statements of these
        self.scans = description.get("scans", [])
        self.series = {}                           # a state of a scan -> the name of its node in the file
        self.now = None                            # the step of a scan being written, counted from 1
        self.series_block = None                   # the names and statements of the states being written together, and their scan
        self.beside_limits = []                    # parameters with a flat prior between limits, and their density as a term
        self.halves()
        self.recognise_covariances()

    # --- names ---

    def new_name(self, name):
        """A name ilike can read, not yet taken: PyMC's names may hold any character."""
        out = ""
        for character in name:
            greek = re.match(r"GREEK (SMALL|CAPITAL) LETTER (\w+)", unicodedata.name(character, ""))
            if greek:
                character = greek.group(2).lower() if greek.group(1) == "SMALL" else greek.group(2).capitalize()
            # (an accented letter as its letter)
            out += unicodedata.normalize("NFKD", character)[0]
        out = re.sub(r"[^A-Za-z0-9_]", "_", out)
        if not out or out[0].isdigit():
            out = "x" + out
        candidate, k = out, 2
        while candidate in self.taken:
            candidate, k = f"{out}_{k}", k + 1
        self.taken.add(candidate)
        if candidate != name:
            self.renamed.append((name, candidate))
        return candidate

    def numbered_name(self, base):
        k = 1
        while f"{base}{k}" in self.taken:
            k += 1
        self.taken.add(f"{base}{k}")
        return f"{base}{k}"

    def loop_name(self, letters="ijl"):
        for name in list(letters) + [f"{letters[0]}{k}" for k in range(1, 100)]:
            if name not in self.taken and name not in self.loops:
                return name
        raise ConversionError("no name is left for a loop's index.")

    # --- data ---

    def data_name(self, k):
        if k not in self.constant_names:
            c = self.constants[k]
            name = c["file_name"] or self.numbered_name("data")
            self.constant_names[k] = name
            self.data[name] = (c["shape"], c["values"])
        return self.constant_names[k]

    def index_name(self, k):
        """The data for an array used as an index: PyMC counts from 0 and ilike from 1."""
        if k not in self.index_names:
            c = self.constants[k]
            base = (c["file_name"] or "") + "_index" if c["file_name"] else None
            if base is None or base in self.taken:
                base = self.numbered_name(base or "index")
            self.taken.add(base)
            self.index_names[k] = base
            self.data[base] = (c["shape"], [v + 1 for v in c["values"]])
        return self.index_names[k]

    @staticmethod
    def position(shape, indices):
        k = 0
        for size, index in zip(shape, indices):
            k = k * size + (index.number - 1)
        return k

    def constant(self, k, indices):
        c = self.constants[k]
        values = c["values"]
        if values and all(v == values[0] for v in values):
            return Text.of(values[0])
        if all(i.number is not None for i in indices):
            return Text.of(values[self.position(c["shape"], indices)])
        if len(c["shape"]) > 2:
            raise ConversionError("data with more than two dimensions cannot be translated.")
        if any(isinstance(v, float) and math.isinf(v) for v in values):
            return self.infinite_constant(k, indices)
        return Text(f"{self.data_name(k)}[{', '.join(i.text for i in indices)}]")

    def infinite_constant(self, k, indices):
        """An element of data with infinite values, which a file cannot hold: its finite values, and where the others are."""
        shape, values = self.constants[k]["shape"], self.constants[k]["values"]
        signs = {v for v in values if isinstance(v, float) and math.isinf(v)}
        if k not in self.split:
            finite = [0 if v in signs else v for v in values]
            for part in (finite, *([int(v == sign) for v in values] for sign in sorted(signs))):
                self.constants.append({"name": None, "file_name": None, "shape": shape, "integer": False, "values": part})
            self.split[k] = len(self.constants) - 1 - len(signs)
            left = {v for v in values if v not in signs}
            if len(left) == 1:      # (one finite value)
                self.constants[self.split[k]]["values"] = list(left) * len(values)
        text = self.constant(self.split[k], indices).text
        for n, sign in enumerate(sorted(signs)):
            text = f"ifelse({self.constant(self.split[k] + 1 + n, indices).text} == 1, {number_text(sign)}, {text})"
        return Text(text)

    # --- indices ---

    def computed(self, k, indices):
        """The index held by an expression of random variables, which must be whole numbers from 0."""
        if not self.counts(k):
            raise ConversionError("an index computed from random variables is translated only if it is made of variables "
                                  "that count from 0, sums and products (in Python a negative index counts from the end).")
        text = self.element(k, indices)
        if text.number is not None:
            return Index(number=int(text.number) + 1)
        if text.unshifted is not None:
            return Index(base=text.unshifted[0], offset=text.unshifted[1] + 1)
        return Index(base=text.within(SUM), offset=1)

    def counts(self, k):
        """Whether an expression is a whole number, 0 or more, by its form."""
        node = self.nodes[k]
        kind = node["kind"]
        if kind == "constant":
            c = self.constants[node["constant"]]
            return c["integer"] and all(v >= 0 for v in c["values"])
        if kind == "step":
            return True
        if kind == "variable":
            if node["name"] in self.deterministics:
                return self.counts(self.deterministics[node["name"]])
            variable = self.variables[node["name"]]
            return variable["distribution"] in COUNTS or (
                variable["distribution"] == "DiscreteUniformRV" and self.limits(variable)[0] >= 0)
        if kind in ("axes", "broadcast", "index", "reshape", "sum"):
            return self.counts(node["input"])
        if kind in ("stack", "join") or kind == "function" and node["function"] in ("Add", "Mul", "Identity", "Cast"):
            return all(self.counts(i) for i in node["inputs"])
        return False

    def sliced(self, index, start, step):
        if index.number is not None:
            return Index(number=start + step * (index.number - 1) + 1)
        if step != 1:
            raise NeedsNumber()
        return Index(base=index.base, offset=index.offset + start)

    def looked_up(self, k, indices):
        """The index held by an array of positions, at the array's own indices."""
        c = self.constants[k]
        values = c["values"]
        if values and all(v == values[0] for v in values):
            return Index(number=values[0] + 1)
        if all(i.number is not None for i in indices):
            return Index(number=values[self.position(c["shape"], indices)] + 1)
        if len(values) > 1 and len(c["shape"]) == 1 and all(v == values[0] + j for j, v in enumerate(values)):
            return Index(base=indices[0].base, offset=indices[0].offset + values[0])
        if len(c["shape"]) > 2:
            raise ConversionError("an index with more than two dimensions cannot be translated.")
        return Index(base=f"{self.index_name(k)}[{', '.join(i.text for i in indices)}]")

    def broadcast(self, node, indices):
        """The indices of an input from those of the result: an axis of size 1 is repeated."""
        shape = self.nodes[node]["shape"]
        indices = indices[len(indices) - len(shape):]
        return [ONE if size == 1 else i for size, i in zip(shape, indices)]

    # --- expressions ---

    def element(self, k, indices):
        """The text of one element of a node."""
        node = self.nodes[k]
        return getattr(self, "element_" + node["kind"])(node, indices)

    def element_constant(self, node, indices):
        return self.constant(node["constant"], indices)

    def element_variable(self, node, indices):
        name = node["name"]
        if name in self.in_place:
            return self.element(self.deterministics[name], indices)
        if name in self.covariances:      # the lower triangle of the Cholesky factor, row by row
            k, row = self.known(indices[0]), 1
            while k > row:
                k, row = k - row, row + 1
            return self.factor(name, row, k)
        text = self.target(self.names[name], indices)
        shift = self.shift(name)
        if shift == 0:
            return Text(text)
        return Text(f"{text} {'+' if shift > 0 else '-'} {abs(shift)}", SUM, unshifted=(text, shift))

    def shift(self, name):
        """What is added to a variable of the file to give PyMC's."""
        if name not in self.variables:
            return 0
        if self.variables[name]["distribution"] == "DiscreteUniformRV":
            return self.limits(self.variables[name])[0] - 1      # (a category of the file)
        return SHIFT.get(self.variables[name]["distribution"], 0)

    def limits(self, variable):
        """The limits of a discrete uniform variable, which must be known."""
        nodes = [self.nodes[k] for k in variable["parameters"]]
        while any(n["kind"] in ("axes", "broadcast") for n in nodes):
            nodes = [self.nodes[n["input"]] if n["kind"] in ("axes", "broadcast") else n for n in nodes]
        if any(n["kind"] != "constant" or len(set(self.constants[n["constant"]]["values"])) != 1 for n in nodes):
            raise ConversionError("a discrete uniform distribution is translated only if its limits are two known numbers.")
        lower, upper = (int(self.constants[n["constant"]]["values"][0]) for n in nodes)
        if upper - lower + 1 > LONGEST:
            raise ConversionError(f"a discrete uniform distribution on {upper - lower + 1} values is too long to be written as a categorical one.")
        return lower, upper

    @staticmethod
    def known(index):
        if index.number is None:
            raise NeedsNumber()
        return index.number

    def through_axes(self, node, indices):
        """The indices of the input of a node that reorders the axes."""
        inner = [ONE] * len(self.nodes[node["input"]]["shape"])
        for axis, index in zip(node["order"], indices):
            if axis is not None:
                inner[axis] = index
        return inner

    def element_axes(self, node, indices):
        return self.element(node["input"], self.through_axes(node, indices))

    def element_broadcast(self, node, indices):
        return self.element(node["input"], self.broadcast(node["input"], indices))

    def element_reshape(self, node, indices):
        if any(i.number is None for i in indices):
            return self.element(node["input"], self.reshaped(node["shape"], self.nodes[node["input"]]["shape"], indices))
        k, inner = self.position(node["shape"], indices), []
        for size in reversed(self.nodes[node["input"]]["shape"]):
            inner.insert(0, Index(number=k % size + 1))
            k //= size
        return self.element(node["input"], inner)

    def reshaped(self, new, old, indices):
        """The indices of the input of a reshape, some of them following a loop.

        The axes are taken in groups, new ones beside the old ones with as many
        elements: one beside one keeps its index; several new ones beside one
        old one (a vector as a matrix) count its elements; and one new one
        beside several (a matrix as a vector) looks its row and column up in data.
        """
        inner, i, j = [], 0, 0
        while i < len(new) or j < len(old):
            if i < len(new) and new[i] == 1:
                i += 1
                continue
            if j < len(old) and old[j] == 1:
                inner.append(ONE)
                j += 1
                continue
            a, b = [i], [j]
            while math.prod(new[k] for k in a) != math.prod(old[k] for k in b):
                if math.prod(new[k] for k in a) < math.prod(old[k] for k in b):
                    a.append(a[-1] + 1)
                else:
                    b.append(b[-1] + 1)
            i, j = a[-1] + 1, b[-1] + 1
            sizes = [old[k] for k in b]
            if len(a) == 1 and len(b) == 1:
                inner.append(indices[a[0]])
                continue
            position = self.counted([new[k] for k in a], [indices[k] for k in a])
            if len(b) == 1:
                inner.append(position)
            elif position.number is not None:
                k, found = position.number - 1, []
                for size in reversed(sizes):
                    found.insert(0, Index(number=k % size + 1))
                    k //= size
                inner += found
            else:
                inner += [self.place(sizes, axis, position) for axis in range(len(sizes))]
        return inner

    @staticmethod
    def counted(sizes, indices):
        """The position, along all the elements, of those at some indices."""
        if len(indices) == 1:
            return indices[0]
        offset, terms = 1, []
        for axis, index in enumerate(indices):
            step = math.prod(sizes[axis + 1:])
            if index.number is not None:
                offset += (index.number - 1) * step
                continue
            offset += (index.offset - 1) * step
            simple = re.fullmatch(r"\w+(\[.*\])?", index.base)
            terms.append(index.base if step == 1 else f"{step} * {index.base if simple else f'({index.base})'}")
        return Index(number=offset) if not terms else Index(base=" + ".join(terms), offset=offset)

    def place(self, sizes, axis, position):
        """The index along one axis of the element at a position, in data."""
        key = (tuple(sizes), axis)
        if key not in self.places:
            step, name = math.prod(sizes[axis + 1:]), self.numbered_name("place")
            self.places[key] = name
            self.data[name] = ([math.prod(sizes)], [k // step % sizes[axis] + 1 for k in range(math.prod(sizes))])
        return Index(base=f"{self.places[key]}[{position.text}]")

    def through_index(self, node, indices):
        """The indices of the input of an indexed node."""
        def shape(entry):
            return self.constants[entry[1]]["shape"] if entry[0] == "array" else self.nodes[entry[1]]["shape"]

        entries = node["entries"]
        arrays = [a for a, e in enumerate(entries) if e[0] in ("array", "computed") and shape(e)]
        # a number beside an array is an array with one value, for the order of the axes
        beside = [a for a, e in enumerate(entries) if e[0] != "slice"] if arrays else []
        if arrays and beside != list(range(beside[0], beside[-1] + 1)):
            raise ConversionError("an index with arrays on separate axes cannot be translated.")
        rank = max((len(shape(entries[a])) for a in arrays), default=0)
        shared, inner, position = None, [], 0
        for entry in entries:
            if entry[0] == "slice":
                index, axis = indices[position], len(inner)
                if index in (ROW, COLUMN):
                    if entry[1:] != [0, 1] or node["shape"][position] != self.nodes[node["input"]]["shape"][axis]:
                        raise NotWhole()
                    inner.append(index)
                else:
                    inner.append(self.sliced(index, entry[1], entry[2]))
                position += 1
                continue
            if shared is None:
                shared = indices[position:position + rank]
                position += rank
                if ROW in shared or COLUMN in shared:
                    raise NotWhole()
            if entry[0] == "at":
                inner.append(Index(number=entry[1] + 1))
                continue
            sizes = shape(entry)
            own = [ONE if size == 1 else i for size, i in zip(sizes, shared[rank - len(sizes):])]
            inner.append(self.looked_up(entry[1], own) if entry[0] == "array" else self.computed(entry[1], own))
        return inner

    def element_index(self, node, indices):
        return self.element(node["input"], self.through_index(node, indices))

    def element_stack(self, node, indices):
        if indices[0].number is None:      # stack([x[0], x[1], ...]) is x
            parts = [self.nodes[k] for k in node["inputs"]]
            if all(p["kind"] == "index" and p["input"] == parts[0]["input"] and p["entries"] == [["at", n]]
                   for n, p in enumerate(parts)):
                return self.element(parts[0]["input"], indices)
        if indices[0].number is None:
            raise NeedsNumber()
        return self.element(node["inputs"][indices[0].number - 1], [])

    def element_join(self, node, indices):
        axis, at = node["axis"], indices[node["axis"]].number
        if at is None:
            return self.joined_loop(node, indices)
        for k in node["inputs"]:
            size = self.nodes[k]["shape"][axis]
            if at <= size:
                return self.element(k, indices[:axis] + [Index(number=at)] + indices[axis + 1:])
            at -= size
        raise AssertionError("an index beyond a join's end")

    def joined_loop(self, node, indices):
        """An element of a join at a loop's index."""
        axis, parts = node["axis"], node["inputs"]
        sizes = [self.nodes[k]["shape"][axis] for k in parts]
        # a scan's first values and then the others are its values
        last = self.nodes[self.through_same(parts[-1])]
        if axis == 0 and last["kind"] == "index" and last["entries"][0] == ["slice", sum(sizes[:-1]), 1]:
            scan = self.nodes[self.through_same(last["input"])]
            if scan["kind"] == "scan" and scan["shape"][0] == node["shape"][0]:
                state, rest = self.scans[scan["scan"]][scan["state"]], indices[1:]
                firsts = [self.element(k, [Index(number=n + 1)] + rest).text for k, size in zip(parts, sizes[:-1]) for n in range(size)]
                if state["initial"] is not None and state["start"] == len(firsts) and firsts == [
                        self.element(state["initial"], [Index(number=n + 1)] + rest).text for n in range(len(firsts))]:
                    return self.element_scan(scan, indices)
        if node["shape"][axis] <= LONGEST or len(parts) > SHORT:
            raise NeedsNumber()
        # (too long to be written one at a time)
        index, end = indices[axis], sum(sizes)
        out = None
        for k, size in reversed(list(zip(parts, sizes))):
            end -= size
            at = ONE if size == 1 else Index(base=index.base, offset=index.offset - end)
            text = self.element(k, indices[:axis] + [at] + indices[axis + 1:]).text
            out = text if out is None else f"ifelse({index.text} <= {end + size}, {text}, {out})"
        return Text(out)

    # --- the states of a scan: series, each element from those before it ---

    def element_step(self, node, indices):
        if self.now.number is not None:
            return Text.of(self.now.number - 1)
        base, shift = self.now.base, self.now.offset - 1
        text = base if shift == 0 else f"{base} {'+' if shift > 0 else '-'} {abs(shift)}"
        return Text(text, ATOM if shift == 0 else SUM, unshifted=(base, shift))

    def element_state(self, node, indices):
        state = self.scans[node["scan"]][node["state"]]
        forward = state["start"] - node["back"]
        at = Index(number=self.now.number + forward) if self.now.number is not None else Index(
            base=self.now.base, offset=self.now.offset + forward)
        if state["constant"] is not None:
            return self.constant(state["constant"], [at] + list(indices))
        return Text(self.target(self.series_name(node["scan"], node["state"]), [at] + list(indices)))

    def element_scan(self, node, indices):
        state = self.scans[node["scan"]][node["state"]]
        if state["initial"] is None:      # (an expression of each step, which no other step reads)
            before, self.now = self.now, indices[0]
            try:
                return self.element(state["value"], indices[1:])
            finally:
                self.now = before
        return Text(self.target(self.series_name(node["scan"], node["state"]), indices))

    def series_name(self, s, j):
        """The name of the node that holds a state, whose statement is written with those of the states it reads."""
        if (s, j) in self.series:
            return self.series[s, j]
        state, start = self.scans[s][j], self.scans[s][j]["start"]
        if start > SHORT:
            raise ConversionError(f"a scan that starts from {start} values is too long to be written out.")
        name = self.series[s, j] = self.numbered_name("series")

        def component(k, before, rest):
            """An element of a vector state, one expression for each of them if they have none in common."""
            try:
                return self.element(k, before + rest).text
            except NeedsNumber:
                if not rest or rest[0].number is not None or state["shape"][1] > SHORT:
                    raise
            texts = [self.element(k, before + [Index(number=n + 1)]).text for n in range(state["shape"][1])]
            out = texts.pop()
            for n in range(len(texts), 0, -1):
                out = f"ifelse({rest[0].text} == {n}, {texts[n - 1]}, {out})"
            return out

        def write(indices):
            t, rest = indices[0], indices[1:]
            self.now = Index(base=t.base, offset=t.offset - start)
            text = component(state["value"], [], rest)
            for n in range(start, 0, -1):
                text = f"ifelse({t.text} == {n}, {component(state['initial'], [Index(number=n)], rest)}, {text})"
            return f"{self.target(name, indices)} <- {text}"

        loops, now, outer = self.loops, self.now, self.series_block
        self.loops, self.series_block = [], ([], []) if outer is None or outer[2] != s else outer[:2]
        block = self.series_block = (*self.series_block, s)
        try:
            lines = self.statements(state["shape"], write, only_loops=True)
        except NeedsNumber:
            raise ConversionError("a scan whose steps do not follow one expression cannot be translated.") from None
        finally:
            self.loops, self.now, self.series_block = loops, now, outer
        block[0].append(name)
        block[1].extend(lines)
        if outer is None or outer[2] != s:      # (states that read each other stay together)
            self.matrix_lines.append(block[:2])
        return name

    # --- the parameters of a density, checked ---

    def limits_of(self, k):
        """Limits that an expression is within by its form, or by the distribution of the variable that it is."""
        node = self.nodes[k]
        while node["kind"] in ("axes", "broadcast", "index"):
            node = self.nodes[node["input"]]
        if node["kind"] == "constant":
            values = self.constants[node["constant"]]["values"]
            return min(values), max(values)
        if node["kind"] == "function" and (node["function"] in ("Exp", "Sqrt", "Sqr", "Abs") or node["function"] in (
                "Mul", "TrueDiv", "Add", "Reciprocal", "Sign") and all(self.limits_of(i)[0] >= 0 for i in node["inputs"])
                or node["function"] == "Pow" and self.limits_of(node["inputs"][0])[0] >= 0):
            return 0, math.inf
        if node["kind"] == "function" and node["function"] == "Sigmoid":
            return 0, 1
        variable = self.variables.get(node["name"]) if node["kind"] == "variable" else None
        if variable is None:
            return -math.inf, math.inf
        if variable["distribution"] in ("BetaRV", "DirichletRV"):
            return 0, 1
        if variable["distribution"] == "UniformRV":
            a, b = (self.nodes[p] for p in variable["parameters"])
            if a["kind"] == b["kind"] == "constant":
                return min(self.constants[a["constant"]]["values"]), max(self.constants[b["constant"]]["values"])
        return (0 if variable["distribution"] in POSITIVE else -math.inf), math.inf

    def never_infinite(self, k):
        """Whether this is log(x) or log(1 - x) of a parameter whose prior keeps it from 0 or 1.

        PyMC's densities ask whether such a log is -inf, which it is only on the limit of the prior.
        """
        def inner(k):
            while self.nodes[k]["kind"] in ("axes", "broadcast"):
                k = self.nodes[k]["input"]
            return k

        node = self.nodes[inner(k)]
        if node.get("function") != "Log":
            return False
        k, limit = inner(node["inputs"][0]), 0
        node = self.nodes[k]
        if node.get("function") == "Sub" and self.known_values(node["inputs"][0], lambda v: v == 1):
            k, limit = inner(node["inputs"][1]), 1
        if self.nodes[k]["kind"] not in ("variable", "index"):
            return False
        lower, upper = self.limits_of(k)
        return lower >= 0 if limit == 0 else upper <= 1

    def implied(self, k):
        """Whether a condition always holds, except on the limits of a prior, where there is no probability."""
        node = self.nodes[k]
        if node["kind"] in ("axes", "broadcast"):
            return self.implied(node["input"])
        if node["kind"] == "constant":
            return all(self.constants[node["constant"]]["values"])
        if node["kind"] != "function" or node["function"] not in ("GT", "GE", "LT", "LE", "AND"):
            return False
        a, b = node["inputs"]
        if node["function"] == "AND":
            return self.implied(a) and self.implied(b)
        if node["function"] in ("LT", "LE"):
            a, b = b, a
        return self.limits_of(a)[0] >= self.limits_of(b)[1]

    def separate(self, k):
        """The conditions that must all hold for one that is made with all()."""
        node = self.nodes[k]
        if node["kind"] == "all" or node["kind"] == "broadcast" and node["shape"] == self.nodes[node["input"]]["shape"]:
            return self.separate(node["input"])
        if node["kind"] == "stack":
            return [c for i in node["inputs"] for c in self.separate(i)]
        return [k]

    def element_check(self, node, indices):
        value, rest = self.element(node["input"], self.broadcast(node["input"], indices)), []
        for k in (c for i in node["inputs"] for c in self.separate(i)):
            if self.implied(k):
                continue
            if math.prod(self.nodes[k]["shape"]) == 1:
                holds = self.truth(k, [ONE] * len(self.nodes[k]["shape"]))
            else:
                wrong = self.total(self.nodes[k]["shape"], lambda at: self.one_if(self.truth(k, at), "0", "1"))
                holds = Text.of(int(wrong.number == 0)) if wrong.number is not None else Text(f"{wrong.within(SUM)} == 0")
            if holds.number == 0:
                return Text.of(-math.inf)
            if holds.number is None:
                rest.append(holds.text)
        if not rest:
            return value
        return Text(f"ifelse({rest[0] if len(rest) == 1 else ' && '.join(f'({t})' for t in rest)}, {value.text}, -Inf)")

    @staticmethod
    def one_if(condition, yes, no):
        if condition.number is not None:
            return Text.of(int(yes if condition.number else no))
        return Text(f"ifelse({condition.text}, {yes}, {no})")

    # --- truncated distributions ---

    def halves(self):
        """A distribution symmetric about 0 and cut there is a half distribution, or an exponential one."""
        for name, variable in self.variables.items():
            cut = variable.get("truncation")
            if cut is None:
                continue
            kind, parameters = variable["distribution"], variable["parameters"]
            centre = {"StudentTRV": 1, "CauchyRV": 0, "LaplaceRV": 0}.get(kind)
            if centre is not None and self.known_values(parameters[centre], lambda v: v == 0) and self.known_values(
                    cut["lower"], lambda v: v == 0) and self.infinite(cut["upper"]):
                variable = {k: v for k, v in variable.items() if k != "truncation"}
                variable["distribution"] = {"StudentTRV": "HalfStudentTRV", "CauchyRV": "HalfCauchyRV", "LaplaceRV": "ExponentialRV"}[kind]
                variable["parameters"] = parameters[:centre] + parameters[centre + 1:]
                self.variables[name] = variable
        self.description = dict(self.description, variables=[self.variables[v["name"]] for v in self.description["variables"]])

    def infinite(self, k):
        while self.nodes[k]["kind"] in ("axes", "broadcast"):
            k = self.nodes[k]["input"]
        return self.nodes[k]["kind"] == "constant" and all(v == math.inf for v in self.constants[self.nodes[k]["constant"]]["values"])

    def known_ends(self, k):
        while self.nodes[k]["kind"] in ("axes", "broadcast"):
            k = self.nodes[k]["input"]
        return self.constants[self.nodes[k]["constant"]]["values"]

    @staticmethod
    def minus(text):
        return number_text(-text.number) if text.number is not None else f"-{text.within(POWER)}"

    def truncated_statements(self, name):
        variable, own = self.variables[name], self.names[name]
        cut, kind, shape = variable["truncation"], variable["distribution"], variable["shape"]
        if "ordered" in variable:
            raise ConversionError("a truncated distribution of an ordered vector cannot be translated.")
        if cut["mass"] is None:
            raise ConversionError(f"a truncated {variable['label']} distribution is translated if its parameters and limits are "
                                  "known numbers, or if it is a StudentT, Cauchy or Laplace around 0 cut at 0.")
        term, mass = self.new_name(f"{own}_density" if variable["value"] is None else f"{own}_truncation"), cut["mass"]
        plain = {k: v for k, v in variable.items() if k != "truncation"}

        def limit(k, indices):
            return self.element(k, self.broadcast(k, indices))

        if variable["value"] is not None:      # the density before it was cut, and what the cut adds
            values = self.constants[variable["value"]]["values"]
            for n, x in enumerate(values):
                at = []
                for size in reversed(shape):
                    at.insert(0, Index(number=n % size + 1))
                    n //= size
                if not limit(cut["lower"], at).number <= x <= limit(cut["upper"], at).number:
                    raise ConversionError("the data have a value outside the limits of the truncated distribution.")
            self.variables[name] = plain
            try:
                lines = self.variable_statements(name)
            finally:
                self.variables[name] = variable
            return lines + self.statements(shape, lambda at: f"factor {term} += {self.minus(self.constant(mass, at))}")
        if kind in DISCRETE:
            raise ConversionError("a truncated distribution of whole numbers is translated for observed variables only.")
        self.beside_limits.append(own)
        # (a uniform prior between two finite limits has a density of its own to take away)
        masses = []
        for n, value in enumerate(self.constants[mass]["values"]):
            at = []
            for size in reversed(shape):
                at.insert(0, Index(number=n % size + 1))
                n //= size
            lower, upper = limit(cut["lower"], at).number, limit(cut["upper"], at).number
            if kind in POSITIVE:
                lower = max(lower, 0)
            masses.append(value - math.log(upper - lower) if math.isfinite(upper - lower) else value)
        if len({math.isfinite(a - b) for a, b in itertools.product(*(self.known_ends(cut[k]) for k in ("upper", "lower")))}) > 1:
            raise ConversionError("a truncated distribution whose limits are finite for some elements only cannot be translated.")
        self.constants.append(dict(self.constants[mass], file_name=None, values=masses))
        density_mass = len(self.constants) - 1

        def write_prior(at):
            lower, upper = limit(cut["lower"], at), limit(cut["upper"], at)
            if kind in POSITIVE and lower.number is not None and lower.number < 0:
                lower = Text.of(0)
            finite = math.isfinite(lower.number or 0) and math.isfinite(upper.number or 0)
            return f"{self.target(own, at)} ~ {'unif' if finite else 'flat'}({lower.text}, {upper.text})"

        def write_density(at):
            text = self.log_density(kind, variable["label"], variable["parameters"], at, self.target(own, at))
            known = self.constant(density_mass, at)
            text = text if known.number == 0 else f"{text} + {number_text(-known.number)}" if (known.number or 0) < 0 else f"{text} - {known.within(PRODUCT)}"
            return f"factor {term} += {text}"

        return self.statements(shape, write_prior) + self.statements(shape, write_density)

    def total(self, sizes, term):
        """The sum of term(indices) over every index of the sizes."""
        if any(size == 0 for size in sizes):
            return Text.of(0)
        if all(size == 1 for size in sizes):
            return term([ONE] * len(sizes))
        before = len(self.loops)
        try:
            inner = []
            for size in sizes:
                if size == 1:
                    inner.append(ONE)
                    continue
                self.loops.append(self.loop_name("kmn"))
                inner.append(Index(base=self.loops[-1]))
            text = term(inner).text
            for index, size in reversed([(i, s) for i, s in zip(inner, sizes) if i.number is None]):
                text = f"sum({index.base} in 1:{size}, {text})"
            return Text(text)
        except NeedsNumber:
            pass
        finally:
            del self.loops[before:]
        if math.prod(sizes) > LONGEST:
            raise ConversionError(f"a sum of {math.prod(sizes)} terms has to be written out term by term: it is too long.")
        out = None
        for k in range(math.prod(sizes)):
            inner = []
            for size in reversed(sizes):
                inner.insert(0, Index(number=k % size + 1))
                k //= size
            out = term(inner) if out is None else self.add(out, term(inner))
        return out

    def element_sum(self, node, indices):
        shape, rest = self.nodes[node["input"]]["shape"], list(indices)

        def term(inner):
            inner, outer = list(inner), list(rest)
            return self.element(node["input"], [(inner if a in node["axes"] else outer).pop(0) for a in range(len(shape))])

        return self.total([shape[a] for a in node["axes"]], term)

    def element_softmax(self, node, indices):
        """An element of softmax(x) or of its log: of a node of the file, where it can be one."""
        if "written" not in node:
            node["written"] = self.synthetic(dict(node, kind="softmax_form", as_log=node["kind"] == "log_softmax"))
        return self.element_of_node(node["written"], node["kind"], indices)

    element_log_softmax = element_softmax

    def synthetic(self, node):
        self.nodes.append(node)
        return len(self.nodes) - 1

    def element_of_node(self, k, base, indices):
        """An element of node k, given a name of its own in the file when it is a number, vector or matrix."""
        if len(self.nodes[k]["shape"]) <= 2:
            try:
                return Text(self.target(self.matrix_node(k, base), indices))
            except NeedsNumber:
                pass
        return self.element(k, indices)

    def element_softmax_form(self, node, indices):
        """exp(x[k]) / sum(exp(x)), while the sum is far from overflow and from 0 (330: the ratio, and the
        sum's square, which the gradient divides by, are then in range too). Beyond that, by the differences
        x - x[k], and for the log with the largest x taken out."""
        axes, shape = node["axes"], self.nodes[node["input"]]["shape"]
        sizes = [shape[a] for a in axes]

        def x(inner):
            inner = list(inner)
            return self.element(node["input"], [inner.pop(0) if a in axes else i for a, i in enumerate(indices)])

        def own():
            return x([indices[a] for a in axes])

        def largest():
            places = itertools.product(*[[Index(number=k + 1) for k in range(size)] for size in sizes])
            return Text(functools.reduce(lambda a, b: f"max({a}, {b})", [x(place).text for place in places]))

        def total(taken):      # (what is taken away is written within the sum, so its own sums have other indices)
            return self.total(sizes, lambda inner: Text(f"exp({x(inner).text} - {taken().within(PRODUCT)})")).text

        if "total" not in node:
            exponentials = self.synthetic({"kind": "function", "function": "Exp", "inputs": [node["input"]], "shape": shape})
            node["total"] = self.synthetic({"kind": "sum", "input": exponentials, "axes": axes,
                                            "shape": [s for a, s in enumerate(shape) if a not in axes]})
        whole = self.element_of_node(node["total"], "total", [i for a, i in enumerate(indices) if a not in axes])
        near, ratio = f"abs(log({whole.text})) < 330", self.divide(Text(f"exp({own().text})"), whole).text
        if not node["as_log"]:
            apart = total(own)
            return Text(f"ifelse({near}, {ratio}, ifelse({apart} < 1e300, exp(-log({apart})), 0))")
        far = f"-log({total(own)})"
        if math.prod(sizes) <= LONGEST_MAXIMUM:
            try:
                far = f"{own().within(PRODUCT)} - {largest().text} - log({total(largest)})"
            except NeedsNumber:
                pass
        return Text(f"ifelse({near} && {own().within(PRODUCT)} > -330, log({ratio}), {far})")

    def element_diagonal(self, node, indices):
        i, j = indices
        if i.text == j.text:
            return self.element(node["input"], [i])
        if i.number is None or j.number is None:
            return Text(f"ifelse({i.text} == {j.text}, {self.element(node['input'], [i]).text}, 0)")
        return Text.of(0)

    # --- a matrix with a node of its own in the file, and a Cholesky factor ---

    def matrix_node(self, k, base):
        """The name of the node of the file that holds a matrix, defined by its elements in two loops."""
        k = self.through_same(k)
        node = self.nodes[k]
        if node["kind"] == "variable" and node["name"] not in self.in_place and node["name"] not in self.covariances and self.shift(node["name"]) == 0:
            return self.names[node["name"]]
        if k not in self.matrix_nodes:
            name = self.numbered_name(base)
            loops, self.loops = self.loops, []
            try:
                line = self.statements(node["shape"], lambda at: f"{self.target(name, at)} <- {self.element(k, at).text}", only_loops=True)
            finally:
                self.loops = loops
            self.matrix_nodes[k] = name
            self.matrix_lines.append(([name], line))
        return self.matrix_nodes[k]

    def through_same(self, k):
        while self.nodes[k]["kind"] == "broadcast" and self.nodes[self.nodes[k]["input"]]["shape"] == self.nodes[k]["shape"]:
            k = self.nodes[k]["input"]
        return k

    def cholesky(self, node):
        """The name of the node that holds the Cholesky factor of a matrix: each element from those before it."""
        k = self.through_same(node["input"])
        if ("cholesky", k) not in self.matrix_nodes:
            size = node["shape"][0]
            try:
                S = self.matrix_node(k, "covariance")
            except NeedsNumber:
                raise ConversionError("the Cholesky factor of a matrix whose elements have no expression in common cannot be translated.") from None
            L = self.numbered_name("factor")
            loops, self.loops = self.loops, []
            i, j = self.loop_name(), None
            self.loops.append(i)
            j = self.loop_name()
            self.loops.append(j)
            m = self.loop_name("kmn")
            self.loops = loops
            self.matrix_nodes["cholesky", k] = L
            self.matrix_lines.append(([L], [
                f"for ({i} in 1:{size}) for ({j} in 1:{size}) {L}[{i}, {j}] <- ifelse({j} > {i}, 0, ifelse({i} == {j}, "
                f"sqrt({S}[{i}, {i}] - sum({m} in 1:({i} - 1), {L}[{i}, {m}]^2)), "
                f"({S}[{i}, {j}] - sum({m} in 1:({j} - 1), {L}[{i}, {m}] * {L}[{j}, {m}])) / {L}[{j}, {j}]))"]))
        return self.matrix_nodes["cholesky", k]

    def element_cholesky(self, node, indices):
        if all(i.number is not None for i in indices) and indices[1].number > indices[0].number:
            return Text.of(0)
        return Text(self.target(self.cholesky(node), indices))

    def factored(self, node):
        """The matrix that a product is, if it is that of its Cholesky factor and the factor's transpose."""
        left, right = (self.nodes[self.through(k)] for k in node["inputs"])
        if left["kind"] != "cholesky" or right["kind"] != "axes" or right["order"] != [1, 0]:
            return None
        other = self.nodes[self.through(right["input"])]
        return left["input"] if other["kind"] == "cholesky" and other["input"] == left["input"] else None

    def element_on_diagonal(self, node, indices):
        return self.element(node["input"], [indices[0], indices[0]])

    def element_inverse(self, node, indices):
        raise OnlyWhole("a matrix inverse, or the solution of a linear system, is translated only as the mean or the "
                        "covariance of a multivariate distribution, not element by element.")

    element_solve = element_inverse

    def whole_vector(self, k):
        """The name of a vector (a variable or a node of the file) that a one-column matrix holds, or None."""
        node = self.nodes[k]
        if node["kind"] == "axes" and node["order"] == [0, None]:
            inner = self.nodes[node["input"]]
            if inner["kind"] == "variable" and inner["name"] not in self.in_place and self.shift(
                    inner["name"]) == 0 and inner["name"] not in self.covariances:
                return self.names[inner["name"]]
        return None

    def element_product(self, node, indices):
        whole = self.factored(node)
        if whole is not None:
            return self.element(whole, indices)
        left, right = node["inputs"]
        for k, at in ((left, indices[0]), (right, indices[1])):      # (one term for a diagonal matrix)
            if self.nodes[self.through_same(k)]["kind"] == "diagonal":
                return self.multiply(self.element(left, [indices[0], indices[0] if k == left else at]),
                                     self.element(right, [at if k == right else indices[0], indices[1]]))
        size = self.nodes[left]["shape"][1]
        a, vector = self.nodes[left], self.whole_vector(right)
        # the row of a data matrix times a vector, as it would be written by hand
        if vector is not None and a["kind"] == "constant" and indices[0].number is None and size > 1:
            values = self.constants[a["constant"]]["values"]
            if any(v != values[0] for v in values):
                return Text(f"{self.data_name(a['constant'])}[{indices[0].text}, ] %*% {vector}", PRODUCT)
        return self.total([size], lambda k: self.multiply(
            self.element(left, [indices[0], k[0]]), self.element(right, [k[0], indices[1]])))

    @staticmethod
    def add(a, b):
        if a.number == 0:
            return b
        if b.number == 0:
            return a
        if b.text.startswith("-") and b.binds >= PRODUCT:
            return Text(f"{a.within(SUM)} - {b.text[1:]}", SUM)
        return Text(f"{a.within(SUM)} + {b.within(SUM)}", SUM)

    @staticmethod
    def multiply(a, b):
        if a.number == 0 or b.number == 0:
            return Text.of(0)
        if a.number == 1:
            return b
        if b.number == 1:
            return a
        # (%*% binds as * does, so a product beside it keeps its brackets)
        left, right = (f"({t.text})" if "%*%" in t.text and t.binds == PRODUCT else t.within(PRODUCT) for t in (a, b))
        return Text(f"{left} * {right}", PRODUCT)

    @staticmethod
    def divide(a, b):
        if b.number == 1:
            return a
        left = f"({a.text})" if "%*%" in a.text and a.binds == PRODUCT else a.within(PRODUCT)
        return Text(f"{left} / {b.within(MINUS)}", PRODUCT)

    def element_function(self, node, indices):
        name = node["function"]
        if name == "Second":      # its first input gives only a shape
            return self.element(node["inputs"][1], self.broadcast(node["inputs"][1], indices))
        if name == "Switch":
            return self.switch(node, indices)
        if name == "Log" and self.nodes[self.through_same(node["inputs"][0])]["kind"] == "softmax":
            inside = self.nodes[self.through_same(node["inputs"][0])]      # (the log of softmax(x): written as log_softmax(x))
            if "log" not in inside:
                inside["log"] = self.synthetic({"kind": "log_softmax", "input": inside["input"], "axes": inside["axes"], "shape": inside["shape"]})
            return self.element(inside["log"], indices)
        if name == "Sign":
            if self.limits_of(node["inputs"][0])[0] >= 0:
                return Text.of(1)
            a = self.element(node["inputs"][0], self.broadcast(node["inputs"][0], indices))
            if a.number is not None:
                return Text.of((a.number > 0) - (a.number < 0))
            return Text(f"ifelse({a.text} > 0, 1, ifelse({a.text} < 0, -1, 0))")
        if name in CONDITIONS:
            chosen = self.condition(node, indices)
            return chosen if chosen.number is not None else Text(f"ifelse({chosen.text}, 1, 0)")
        a = [self.element(k, self.broadcast(k, indices)) for k in node["inputs"]]
        return self.combine(name, a)

    def combine(self, name, a):
        """A function of texts."""
        if name in ("Add", "Mul"):
            out = a[0]
            for b in a[1:]:
                out = self.add(out, b) if name == "Add" else self.multiply(out, b)
            return out
        if name == "Sub":
            if a[1].number == 0:
                return a[0]
            return Text(f"{a[0].within(SUM)} - {a[1].within(PRODUCT)}", SUM)
        if name == "TrueDiv":
            return self.divide(*a)
        if name == "Reciprocal":
            return self.divide(Text.of(1), a[0])
        if name == "Neg":
            return Text(f"-{a[0].within(POWER)}", MINUS)
        if name == "Pow":
            return Text(f"{a[0].within(ATOM)}^{a[1].within(ATOM)}", POWER)
        if name == "Sqr":
            return Text(f"{a[0].within(ATOM)}^2", POWER)
        if name in ("Identity", "Cast"):
            return a[-1]
        if name == "LogAddExp" and len(a) == 2:
            return Text(f"max({a[0].text}, {a[1].text}) + log1p(exp(-abs({a[0].within(SUM)} - {a[1].within(PRODUCT)})))", SUM)
        if name == "Softplus":
            return Text(f"max({a[0].text}, 0) + log1p(exp(-abs({a[0].text})))", SUM)
        if name == "Log1mexp":
            return Text(f"log(-expm1({a[0].text}))")
        if name in FUNCTIONS:
            return Text(f"{FUNCTIONS[name]}({', '.join(x.text for x in a)})")
        raise ConversionError(f"the function {name} cannot be translated.")

    def element_unknown(self, node, indices):
        raise ConversionError(f"{node['operation']} cannot be translated.")

    # --- conditions ---

    def condition(self, node, indices):
        """A condition, as ifelse takes it: a text, or one with a number (1 or 0) if it is known."""
        name = node["function"]
        inputs = [(k, self.broadcast(k, indices)) for k in node["inputs"]]
        if name in ("AND", "OR", "Invert"):
            parts = [self.truth(k, at) for k, at in inputs]
            known = [t.number for t in parts]
            if name == "Invert":
                return Text.of(1 - known[0]) if known[0] is not None else Text(f"!({parts[0].text})")
            decides = 0 if name == "AND" else 1
            if decides in known:
                return Text.of(decides)
            rest = [t for t in parts if t.number is None]
            if len(rest) < 2:
                return rest[0] if rest else Text.of(1 - decides)
            return Text(f"({rest[0].text}) {'&&' if name == 'AND' else '||'} ({rest[1].text})")
        if name in ("IsInf", "IsNan"):
            a = self.element(*inputs[0])
            if a.number is not None:
                return Text.of(int(name == "IsInf" and math.isinf(a.number)))
            return Text(f"abs({a.text}) == Inf" if name == "IsInf" else f"{a.within(SUM)} != {a.within(SUM)}")
        a, b = (self.element(k, at) for k, at in inputs)
        symbol, holds = COMPARISONS[name]
        if name == "EQ" and any(self.never_infinite(inputs[n][0]) and other.number == -math.inf for n, other in ((0, b), (1, a))):
            return Text.of(0)
        if a.number is not None and b.number is not None:
            return Text.of(int(holds(a.number, b.number)))
        return Text(f"{a.within(SUM)} {symbol} {b.within(SUM)}")

    def truth(self, k, indices):
        """An expression used as a condition (true unless 0)."""
        node = self.nodes[k]
        if node["kind"] == "axes":
            return self.truth(node["input"], self.through_axes(node, indices))
        if node["kind"] == "broadcast":
            return self.truth(node["input"], self.broadcast(node["input"], indices))
        if node["kind"] == "function" and node["function"] in CONDITIONS:
            return self.condition(node, indices)
        text = self.element(k, indices)
        if text.number is not None:
            return Text.of(int(text.number != 0))
        return text if text.binds == ATOM else Text(f"{text.within(SUM)} != 0")

    def switch(self, node, indices):
        """One of two expressions, of which ilike computes only the one chosen."""
        which, *branches = node["inputs"]
        chosen = self.truth(which, self.broadcast(which, indices))
        if chosen.number is not None:
            k = branches[0 if chosen.number else 1]
            return self.element(k, self.broadcast(k, indices))
        a, b = (self.element(k, self.broadcast(k, indices)) for k in branches)
        return Text(f"ifelse({chosen.text}, {a.text}, {b.text})")

    def known_values(self, k, holds):
        node = self.nodes[k]
        while node["kind"] in ("axes", "broadcast"):
            node = self.nodes[node["input"]]
        return node["kind"] == "constant" and all(math.isfinite(v) and holds(v)
                                                  for v in self.constants[node["constant"]]["values"])

    def positive_variable(self, variable):
        return variable["distribution"] in POSITIVE or (
            variable["distribution"] == "UniformRV" and self.known_values(variable["parameters"][0], lambda v: v >= 0))

    # --- a covariance matrix with LKJ correlations ---

    def recognise_covariances(self):
        """Mark what is made from an LKJCholeskyCov.

        PyMC's variable is the Cholesky factor of a covariance matrix, and the
        file has the correlations and the standard deviations instead: the
        same prior, with other coordinates. So the factor's product with its
        transpose, and PyMC's own expressions for the correlations and the
        standard deviations, are known in terms of these.
        """
        for name, variable in self.variables.items():
            if variable["distribution"] == LKJ:
                self.covariances[name] = None
        if not self.covariances:
            return
        for k, node in enumerate(self.nodes):
            kind = self.covariance_part(node)
            if kind is not None:
                self.nodes[k] = {"shape": node["shape"], "kind": kind[0], "name": kind[1]}
        for name in self.covariances:
            found = {}
            for deterministic, k in self.deterministics.items():
                node = self.nodes[self.through(k)]
                if node["kind"] in ("lkj_corr", "lkj_sd") and node["name"] == name and node["kind"] not in found:
                    found[node["kind"]] = self.names[deterministic]
                    self.same.add(deterministic)
            self.covariances[name] = (found.get("lkj_corr") or self.new_name(f"{name}_corr"),
                                      found.get("lkj_sd") or self.new_name(f"{name}_stds"))

    def through(self, k):
        """A node without the operations that return their input."""
        while True:
            node = self.nodes[k]
            if node["kind"] == "broadcast" and self.nodes[node["input"]]["shape"] == node["shape"]:
                k = node["input"]
            elif node["kind"] == "variable" and node["name"] in self.deterministics:
                k = self.deterministics[node["name"]]
            else:
                return k

    def covariance_part(self, node):
        def part(k, kind):
            found = self.nodes[self.through(k)]
            return found["name"] if found["kind"] == kind else None

        def one_over_sd(k, order):      # one over the standard deviations, along the rows or the columns
            axes = self.nodes[k]
            over = self.nodes[self.through(axes["input"])] if axes["kind"] == "axes" and axes["order"] == order else {}
            if over.get("function") == "Reciprocal":
                return part(over["inputs"][0], "lkj_sd")
            if over.get("function") == "TrueDiv" and self.known_values(over["inputs"][0], lambda v: v == 1):
                return part(over["inputs"][1], "lkj_sd")
            return None

        kind, name = node["kind"], None
        if kind == "unpacked":
            inner = self.nodes[node["input"]]
            if inner["kind"] == "variable" and inner["name"] in self.covariances:
                return "lkj_factor", inner["name"]
        elif kind == "product":
            name = part(node["inputs"][0], "lkj_factor")
            other = self.nodes[node["inputs"][1]]
            if name and other["kind"] == "axes" and other["order"] == [1, 0] and part(other["input"], "lkj_factor") == name:
                return "lkj_cov", name
        elif kind == "function" and node["function"] == "Sqrt":
            inner = self.nodes[self.through(node["inputs"][0])]
            name = part(inner["input"], "lkj_cov") if inner["kind"] == "on_diagonal" else None
            if name:
                return "lkj_sd", name
        elif kind == "function" and node["function"] == "Mul" and len(node["inputs"]) == 2:
            inner = self.nodes[self.through(node["inputs"][0])]
            if inner.get("function") == "Mul" and len(inner["inputs"]) == 2:
                name = part(inner["inputs"][1], "lkj_cov")
                if name and name == one_over_sd(inner["inputs"][0], [None, 0]) == one_over_sd(node["inputs"][1], [0, None]):
                    return "lkj_corr", name
        return None

    def element_lkj_corr(self, node, indices):
        if indices[0].text == indices[1].text:
            return Text.of(1)
        return Text(self.target(self.covariances[node["name"]][0], indices))

    def element_lkj_sd(self, node, indices):
        return Text(self.target(self.covariances[node["name"]][1], indices))

    def element_lkj_cov(self, node, indices):
        row, column = (self.element_lkj_sd(node, [i]) for i in indices)
        if row.text == column.text:
            return Text(f"{row.text}^2", POWER)
        return self.multiply(self.multiply(row, column), self.element_lkj_corr(node, indices))

    def element_lkj_factor(self, node, indices):
        return self.factor(node["name"], *(self.known(i) for i in indices))

    def factor(self, name, i, j):
        """An element of the Cholesky factor: a standard deviation times one of the correlations' factor."""
        if j > i:
            return Text.of(0)
        size = self.covariance_size(self.variables[name])
        if size > LONGEST_CHOLESKY:
            raise ConversionError(f"the Cholesky factor of a covariance matrix of {size} variables is too long to be written "
                                  "by elements: it is translated only as the chol of a multivariate distribution.")
        return self.multiply(self.element_lkj_sd({"name": name}, [Index(number=i)]), self.correlation_factor(name, i, j))

    def correlation_factor(self, name, i, j):
        """An element of the Cholesky factor of the correlations, as a node of the file unless it is a correlation."""
        if i == 1:
            return Text.of(1)
        if j == 1:
            return Text(f"{self.covariances[name][0]}[{i}, 1]")
        if (name, i, j) not in self.factor_nodes:
            before = [(self.correlation_factor(name, i, k), self.correlation_factor(name, j, k)) for k in range(1, j)]
            if i == j:
                value = f"sqrt(1{''.join(f' - {a.text}^2' for a, _ in before)})"
            else:
                left = f"{self.covariances[name][0]}[{i}, {j}]{''.join(f' - {a.text} * {b.text}' for a, b in before)}"
                value = f"({left}) / {self.correlation_factor(name, j, j).text}"
            node = self.new_name(f"{self.names[name]}_{i}_{j}")
            self.factor_nodes[name, i, j] = (node, f"{node} <- {value}")
        return Text(self.factor_nodes[name, i, j][0])

    @staticmethod
    def covariance_size(variable):
        return int((math.sqrt(8 * variable["shape"][0] + 1) - 1) / 2 + 0.5)

    def covariance_statements(self, name):
        variable = self.variables[name]
        size, scales = self.covariance_size(variable), variable["scales"]
        if len(variable["shape"]) != 1 or variable["value"] is not None or size < 2:
            raise ConversionError("LKJCholeskyCov is translated for one matrix, of two variables or more, that is a parameter.")
        if not self.positive_variable(scales) or scales["distribution"] in WHOLE_VECTOR:
            raise ConversionError(f"the distribution {scales['label']} of the standard deviations of LKJCholeskyCov cannot be "
                                  "translated: it is not one of positive numbers.")
        correlations, sds = self.covariances[name]
        eta = self.element(variable["parameters"][0], [])
        scales = dict(scales, shape=[size])
        return [f"{correlations} ~ lkj({eta.text}, {size})"] + self.statements(
            [size], lambda indices: f"{self.target(sds, indices)} ~ {self.distribution(scales, indices)}")

    # --- whole vectors and matrices ---

    def whole(self, k, indices, relaxed=False):
        """The text of a vector (one index is ROW) or a matrix (one is ROW and one COLUMN).

        With relaxed, the parts that cannot be written whole are written by
        their elements; otherwise they raise NotWhole.
        """
        if ROW not in indices:      # one row of a matrix is a vector, as any other
            indices = [ROW if i is COLUMN else i for i in indices]
        node = self.nodes[k]
        kind = node["kind"]
        if kind == "constant":
            return self.whole_constant(node["constant"], indices)
        if kind == "variable":
            return self.whole_variable(node, indices, relaxed)
        if kind == "axes":
            return self.whole(node["input"], self.through_axes(node, indices), relaxed)
        if kind == "index":
            return self.whole(node["input"], self.through_index(node, indices), relaxed)
        if kind == "broadcast":
            return self.whole_part(node["input"], indices, indices, relaxed, scalar=False)
        if kind in ("lkj_corr", "lkj_sd"):
            return self.called(self.covariances[node["name"]][0 if kind == "lkj_corr" else 1], indices)
        if kind == "product":
            covariance = self.factored(node)
            if covariance is not None:
                own = self.matrix_nodes.get(self.through_same(covariance))
                return self.called(own, indices) if own else self.whole_or_written(covariance, indices)
            return self.whole_product(node, indices, relaxed)
        if kind == "cholesky":
            return self.called(self.cholesky(node), indices)
        if kind in ("inverse", "solve"):
            return self.whole_solution(node, indices, relaxed)
        if kind == "function":
            return self.whole_function(node, indices, relaxed)
        raise NotWhole()

    def called(self, name, indices):
        """A vector or matrix variable, a row of one, or its transpose."""
        if len(indices) == 1 or indices == [ROW, COLUMN]:
            return Text(name)
        if indices == [COLUMN, ROW]:
            return Text(f"t({name})")
        if indices[1] is ROW:
            return Text(f"{name}[{indices[0].text}, ]")
        raise NotWhole()      # (a column)

    def whole_constant(self, k, indices):
        c = self.constants[k]
        if len(c["shape"]) > 2:
            raise ConversionError("data with more than two dimensions cannot be translated.")
        size = math.prod(n for n, i in zip(c["shape"], indices) if i in (ROW, COLUMN))
        if size <= SHORT and not c["file_name"] and k not in self.constant_names and all(i.number is not None or i in (ROW, COLUMN) for i in indices):
            return self.written(c["shape"], indices, lambda at: self.constant(k, at))
        return self.called(self.data_name(k), indices)

    def whole_variable(self, node, indices, relaxed):
        name = node["name"]
        if name in self.variables:
            if self.shift(name) != 0 or name in self.covariances:
                raise NotWhole()
            return self.called(self.names[name], indices)
        # (a node of the file written by elements can be read whole but not by rows)
        if name in self.in_place or any(i not in (ROW, COLUMN) for i in indices):
            return self.whole(self.deterministics[name], indices, relaxed)
        return self.called(self.names[name], indices)

    def whole_part(self, k, indices, wanted, relaxed, scalar=True):
        """An operand of an operation on whole vectors or matrices: one with the same axes, or a number."""
        indices = self.broadcast(k, indices)
        free = [i for i in indices if i in (ROW, COLUMN)]
        node = self.nodes[k]
        same = node["kind"] == "constant" and len(set(self.constants[node["constant"]]["values"])) == 1
        if scalar and (not free or same):
            return self.element(k, [ONE if i in (ROW, COLUMN) else i for i in indices]), True
        if set(free) != {i for i in wanted if i in (ROW, COLUMN)}:
            raise NotWhole()
        text = self.whole_or_written(k, indices) if relaxed else self.whole(k, indices)
        return (text, False) if scalar else text

    def whole_function(self, node, indices, relaxed):
        name = node["function"]
        if name in ("Second", "Identity", "Cast"):
            return self.whole_part(node["inputs"][-1], indices, indices, relaxed, scalar=False)
        if name not in ("Add", "Sub", "Mul", "TrueDiv", "Neg"):
            raise NotWhole()
        parts = [self.whole_part(k, indices, indices, relaxed) for k in node["inputs"]]
        texts, numbers = [t for t, _ in parts], [n for _, n in parts]
        if all(numbers):
            raise NotWhole()
        if name in ("Add", "Sub") and any(numbers) and not (texts[-1].number == 0 and numbers[-1]):
            # ilike adds vectors of the same size only: the number is repeated beside a matrix operation,
            # and otherwise the sum is written with its elements
            if not any(re.search(r"%\*%|solve\(", t.text) for t, n in parts if not n):
                raise NotWhole()
            texts = [self.written(node["shape"], indices, lambda at, t=t: t) if n else t for t, n in parts]
        if name == "Mul" and (numbers.count(False) > 1 or any(t.number == 0 for t in texts)) or name == "TrueDiv" and not numbers[1]:
            raise NotWhole()
        return self.combine(name, texts)

    def matrix_operand(self, text):
        return text.within(POWER)      # %*% binds more tightly than * and /

    def whole_product(self, node, indices, relaxed):
        left, right = node["inputs"]
        i, j = indices
        if i in (ROW, COLUMN) and j in (ROW, COLUMN):
            if i is COLUMN:      # t(A B) = t(B) t(A)
                a, b = self.whole_or_written(right, [COLUMN, ROW]), self.whole_or_written(left, [COLUMN, ROW])
            else:
                a, b = self.whole_or_written(left, [ROW, COLUMN]), self.whole_or_written(right, [ROW, COLUMN])
        elif i is ROW:
            a, b = self.whole_or_written(left, [ROW, COLUMN]), self.whole_or_written(right, [ROW, j])
        else:      # a row of A B, as the vector t(B) (row of A)
            a, b = self.whole_or_written(right, [COLUMN, ROW]), self.whole_or_written(left, [i, ROW])
        return Text(f"{self.matrix_operand(a)} %*% {self.matrix_operand(b)}", PRODUCT)

    def whole_solution(self, node, indices, relaxed):
        matrix = node["inputs"][0] if node["kind"] == "solve" else node["input"]
        if node["kind"] == "solve" and indices[0] is ROW:
            right = self.whole_or_written(node["inputs"][1], indices)
            return Text(f"solve({self.whole_or_written(matrix, [ROW, COLUMN]).text}, {right.text})")
        if node["kind"] == "inverse" and set(indices) == {ROW, COLUMN}:
            return Text(f"solve({self.whole_or_written(matrix, indices).text})")
        raise OnlyWhole("part of a matrix inverse, or of the solution of a linear system, cannot be translated.")

    def written(self, shape, indices, element):
        """A vector or a matrix written out: [a, b] or [[a, b], [c, d]]."""
        free = [i for i in (ROW, COLUMN) if i in indices]
        sizes = [shape[indices.index(i)] for i in free]
        if math.prod(sizes) > LONGEST:
            raise ConversionError(f"a vector or matrix of {math.prod(sizes)} elements has to be written out: it is too long.")

        def at(*numbers):
            known = dict(zip(free, numbers))
            return element([Index(number=known[i]) if i in known else i for i in indices]).text

        if len(free) == 1:
            return Text(f"[{', '.join(at(r) for r in range(1, sizes[0] + 1))}]")
        rows = (", ".join(at(r, c) for c in range(1, sizes[1] + 1)) for r in range(1, sizes[0] + 1))
        return Text(f"[{', '.join(f'[{row}]' for row in rows)}]")

    def whole_or_written(self, k, indices, shape=None):
        """A whole vector or matrix, by ilike's operations if they can write it and by its elements if not."""
        own = self.nodes[k]["shape"]
        shape = shape or own
        # (a parameter with one value for all the elements is written out)
        if shape == own:
            try:
                return self.whole(k, indices)
            except NotWhole:
                pass
        if shape == own and set(indices) == {ROW, COLUMN} and math.prod(shape) > LARGE:
            # (a large matrix, as the covariance of a Gaussian process: by a node, if its elements have one expression)
            try:
                return self.called(self.matrix_node(k, "covariance"), indices)
            except (NeedsNumber, OnlyWhole):
                pass
        try:
            return self.written(shape, indices, lambda at: self.element(k, self.broadcast(k, at)))
        except OnlyWhole:
            try:
                return self.whole(k, indices, relaxed=True)
            except NotWhole:
                pass
            raise

    # --- statements ---

    def rate(self, k, indices):
        """One over a scale: PyMC stores scales where ilike takes rates."""
        node = self.nodes[k]
        while node["kind"] in ("axes", "broadcast"):
            if node["kind"] == "broadcast":
                k, indices = node["input"], self.broadcast(node["input"], indices)
            else:
                k, indices = node["input"], self.through_axes(node, indices)
            node = self.nodes[k]
        if node["kind"] == "function" and node["function"] == "Reciprocal":
            return self.element(node["inputs"][0], self.broadcast(node["inputs"][0], indices))
        scale = self.element(k, indices)
        if scale.number is not None and scale.number != 0:
            # the rate the user wrote, if it is a short number with this scale
            short = float(f"{1 / scale.number:.12g}")
            return Text.of(short if 1 / short == scale.number else 1 / scale.number)
        return self.divide(Text.of(1), scale)

    def distribution(self, variable, indices):
        """The right-hand side of a variable's statement, for one element (or one vector)."""
        kind, parameters = variable["distribution"], variable["parameters"]

        def at(j):
            return self.element(parameters[j], self.broadcast(parameters[j], indices))

        def rate(j):
            return self.rate(parameters[j], self.broadcast(parameters[j], indices))

        def whole(j, what):
            node = self.nodes[parameters[j]]
            free = [ROW] if what == "v" else [ROW, COLUMN]
            size = variable["shape"][-1]
            lead = indices[len(indices) - (len(node["shape"]) - len(free)):]
            lead = [ONE if n == 1 else i for n, i in zip(node["shape"], lead)]
            return self.whole_or_written(parameters[j], lead + free, node["shape"][:len(lead)] + [size] * len(free))

        if kind in WHOLE_VECTOR:
            name, kinds = WHOLE_VECTOR[kind]
            arguments = [at(j) if what == "s" else whole(j, what) for j, what in enumerate(kinds)]
            return f"{name}({', '.join(a.text for a in arguments)})"
        if kind == "CategoricalRV":
            lead = self.broadcast(parameters[0], indices + [ROW])
            lead[-1] = ROW      # (also when there is one category)
            return f"categorical({self.whole_or_written(parameters[0], lead).text})"
        if kind == "DiscreteUniformRV":
            lower, upper = self.limits(variable)
            size = upper - lower + 1
            if size > SHORT and size not in self.uniform:
                self.uniform[size] = self.numbered_name("data")
                self.data[self.uniform[size]] = ([size], [1 / size] * size)
            return f"categorical({self.uniform[size] if size > SHORT else '[' + ', '.join([number_text(1 / size)] * size) + ']'})"
        name = SAME_PARAMETERS.get(kind) or SAME_PARAMETERS_DISCRETE.get(kind)
        if name:
            arguments = [at(j) for j in range(len(parameters))]
        elif kind == "ExponentialRV":
            name, arguments = "exp", [rate(0)]
        elif kind == "GammaRV":
            name, arguments = "gamma", [at(0), rate(1)]
        elif kind == "HalfNormalRV":
            if at(0).number != 0:
                raise ConversionError("a half-normal distribution that does not start at 0 cannot be translated.")
            name, arguments = "halfnorm", [at(1)]
        elif kind == "GeometricRV":
            name, arguments = "geom", [at(0)]
        elif kind == "FlatRV":
            name, arguments = "flat", []
        elif kind == "HalfFlatRV":
            name, arguments = "flat", [Text.of(0), Text.of(math.inf)]
        else:
            raise ConversionError(f"the distribution {variable['label']} cannot be translated.")
        return f"{name}({', '.join(a.text for a in arguments)})"

    def log_density(self, kind, label, parameters, indices, x, values=None):
        """The log density of one element as an expression: of a mixture's component, or a term beside a flat prior.

        x is the element's text and values the data it may be (None for a parameter), which decide whether the
        limits of the distribution have to be written.
        """
        if kind == "ExponentialRV":
            a = [self.rate(parameters[0], self.broadcast(parameters[0], indices))]
        elif kind == "GammaRV":
            a = [self.element(parameters[0], self.broadcast(parameters[0], indices)),
                 self.rate(parameters[1], self.broadcast(parameters[1], indices))]
        else:
            a = [self.element(k, self.broadcast(k, indices)) for k in parameters]
        p = [t.within(ATOM) for t in a]      # each parameter, in brackets unless it is a name or a positive number

        def log(text):      # (nothing for log(1))
            return "" if text == "1" else f" - log({text})"

        def scaled(m, s):      # (x - m) / s
            shifted = x if m == "0" else f"{x} - {m}"
            return shifted if s == "1" else f"({shifted}) / {s}" if m != "0" else f"{x} / {s}"

        half, root = "0.6931471805599453", "0.9189385332046728"      # log 2, and log(2 pi) / 2
        lower, limits = None, None      # the least value (and whether it is one), and other limits
        if kind == "NormalRV":
            text = f"-0.5 * ({scaled(p[0], p[1])})^2{log(p[1])} - {root}"
        elif kind == "LogNormalRV":
            z = f"log({x})" if p[0] == "0" else f"log({x}) - {p[0]}"
            text, lower = f"-0.5 * (({z}) / {p[1]})^2 - log({x}){log(p[1])} - {root}", (0, False)
        elif kind == "HalfNormalRV" and p[0] == "0":
            text, lower = f"{half} - 0.5 * ({scaled('0', p[1])})^2{log(p[1])} - {root}", (0, True)
        elif kind == "ExponentialRV":
            text, lower = f"log({p[0]}) - {p[0]} * {x}", (0, True)
        elif kind == "GammaRV":
            text, lower = f"{p[0]} * log({p[1]}) - lgamma({p[0]}) + ({p[0]} - 1) * log({x}) - {p[1]} * {x}", (0, False)
        elif kind == "InvGammaRV":
            text, lower = f"{p[0]} * log({p[1]}) - lgamma({p[0]}) - ({p[0]} + 1) * log({x}) - {p[1]} / {x}", (0, False)
        elif kind == "WeibullBetaRV":
            text = f"log({p[0]}){log(p[1])} + ({p[0]} - 1) * log({x} / {p[1]}) - ({x} / {p[1]})^{p[0]}"
            lower = (0, False)
        elif kind == "BetaRV":
            text = (f"lgamma({p[0]} + {p[1]}) - lgamma({p[0]}) - lgamma({p[1]}) + ({p[0]} - 1) * log({x}) "
                    f"+ ({p[1]} - 1) * log(1 - {x})")
            limits = None if values is not None and all(0 < v < 1 for v in values) else f"{x} > 0 && {x} < 1"
        elif kind == "UniformRV":
            text, limits = f"-log({p[1]} - {p[0]})", f"{x} >= {p[0]} && {x} <= {p[1]}"
        elif kind in ("StudentTRV", "HalfStudentTRV"):
            nu, s = p[0], p[-1]
            z = scaled(p[1] if kind == "StudentTRV" else "0", s)
            text = (f"lgamma(({nu} + 1) / 2) - lgamma({nu} / 2) - 0.5 * log(3.141592653589793 * {nu}){log(s)} "
                    f"- ({nu} + 1) / 2 * log1p(({z})^2 / {nu})")
            if kind == "HalfStudentTRV":
                text, lower = f"{half} + {text}", (0, True)
        elif kind in ("CauchyRV", "HalfCauchyRV"):
            text = f"-1.1447298858494002{log(p[-1])} - log1p(({scaled(p[0] if len(p) == 2 else '0', p[-1])})^2)"
            if kind == "HalfCauchyRV":
                text, lower = f"{half} {text.replace('-', '- ', 1)}", (0, True)
        elif kind == "LaplaceRV":
            text = f"-log(2 * {p[1]}) - abs({scaled(p[0], p[1])})"
        elif kind == "LogisticRV":
            z = scaled(p[0], p[1])
            text = f"-abs({z}){log(p[1])} - 2 * log1p(exp(-abs({z})))"      # (the density is symmetric)
        elif kind == "PoissonRV":
            text, lower = f"{x} * log({p[0]}) - {p[0]} - lgamma({x} + 1)", (0, True)
        elif kind == "BernoulliRV":
            text, lower = f"ifelse({x} == 1, log({p[0]}), log(1 - {p[0]}))", (0, True)
        elif kind == "BinomialRV":
            text = (f"lgamma({p[0]} + 1) - lgamma({x} + 1) - lgamma({p[0]} - {x} + 1) + {x} * log({p[1]}) "
                    f"+ ({p[0]} - {x}) * log(1 - {p[1]})")
            limits = f"{x} >= 0 && {x} <= {p[0]}"
        elif kind == "NegBinomialRV":
            text = (f"lgamma({x} + {p[0]}) - lgamma({p[0]}) - lgamma({x} + 1) + {p[0]} * log({p[1]}) "
                    f"+ {x} * log(1 - {p[1]})")
            lower = (0, True)
        elif kind == "GeometricRV":      # (PyMC's: the trials up to the success)
            text, lower = f"log({p[0]}) + ({x} - 1) * log(1 - {p[0]})", (1, True)
        elif kind == "DiracDeltaRV":
            text, limits = "0", f"{x} == {p[0]}"
        else:
            raise ConversionError(f"the distribution {label} cannot be written as an expression, which it is needed as here.")
        if lower is not None:
            least, included = lower
            if values is not None and not included and any(v == least for v in values):
                raise ConversionError(f"the data have a value of {least}, at the limit of the distribution {label}.")
            if values is None or not all(v >= least for v in values):
                limits = f"{x} {'>=' if included else '>'} {least}"
        return f"ifelse({limits}, {text}, -Inf)" if limits else text

    def mixture_statements(self, name):
        """A mixture's log density, log sum_k w_k f_k(y), as a factor.

        The terms log w_k + log f_k(y) are a node, and the logs of their partial sums another, each from the one before
        it: a node that reads its own earlier elements is computed once in an evaluation.
        """
        variable = self.variables[name]
        shape, value = variable["shape"], variable["value"]
        weights, *parameters = variable["parameters"]
        size = self.nodes[weights]["shape"][-1]
        given = variable["components"]
        lines = self.enumerated_mixture(name, size)
        if lines:
            return lines
        for c in given:
            if c["vector"]:
                raise ConversionError(f"a mixture of distributions of vectors ({c['label']}) cannot be translated.")
        if size > LONGEST_MIXTURE:
            raise ConversionError(f"a mixture of {size} components is too long to be written out.")
        if value is None and any(c["distribution"] not in REAL_LINE for c in given):
            raise ConversionError("a mixture is translated for observed variables, or for parameters if its components "
                                  "are on the whole real line.")
        own = self.names[name]
        values = self.constants[value]["values"] if value is not None else None
        term, total = self.new_name(f"{own}_term"), self.new_name(f"{own}_sum")
        factor = self.new_name(f"{own}_mixture")

        def log_weight(indices, k):
            weight = self.element(weights, self.broadcast(weights, indices + [k]))
            return Text.of(math.log(weight.number)).text if weight.number else f"log({weight.text})"

        def density(indices, k):
            c = given[0] if len(given) == 1 else given[k.number - 1] if k.number is not None else None
            if c is None:
                raise NeedsNumber()
            return self.log_density(c["distribution"], c["label"], parameters[c["from"]:c["to"]],
                                    indices + [k] if len(given) == 1 else indices, self.target(own, indices), values)

        def for_component(write, indices, k):      # in terms of k, or a choice between the components
            if k.number is not None:
                return write(indices, k)
            try:
                return write(indices, k)
            except NeedsNumber:
                texts = [write(indices, Index(number=n)) for n in range(1, size + 1)]
                text = texts.pop()
                for n in range(size - 1, 0, -1):
                    text = f"ifelse({k.text} == {n}, {texts[n - 1]}, {text})"
                return text

        def write_term(indices):
            *at, k = indices
            first, second = for_component(log_weight, at, k), for_component(density, at, k)
            return f"{first} {'- ' + second[1:] if second[0] == '-' else '+ ' + second}"

        try:
            lines = self.mixture_of_matrix(shape, size, own, factor, write_term) if len(shape) == 2 else None
            if lines is None:
                lines = self.statements(shape + [size], lambda at: f"{self.target(term, at)} <- {write_term(at)}", only_loops=True)
                impossible = "-Inf" in lines[0]      # (a component may have density 0: the log of 0 + 0 is taken apart)

                def write_sum(at):
                    *lead, k = at
                    this, before = self.target(term, at), self.target(total, lead + [Index(base=k.base, offset=-1)])
                    both = f"max({before}, {this}) + log1p(exp(-abs({before} - {this})))"
                    if impossible:
                        both = f"ifelse({this} == -Inf, {before}, {both})"
                    return f"{self.target(total, at)} <- ifelse({k.text} == 1, {self.target(term, lead + [ONE])}, {both})"

                lines += self.statements(shape + [size], write_sum, only_loops=True)
                lines += self.statements(shape, lambda at: f"factor {factor} += {self.target(total, at + [Index(number=size)])}",
                                         only_loops=True)
        except NeedsNumber:
            raise ConversionError("the parameters of its components cannot be written in terms of the index of a loop.") from None
        if value is None:
            self.mixed.append(own)
            lines = self.statements(shape, lambda at: f"{self.target(own, at)} ~ flat()", only_loops=True) + lines
        return lines

    def enumerated_mixture(self, name, size):
        """A mixture of one distribution for a vector of data (or the rows of a matrix), with an allocation for each value that ilike sums out
        (integrate z with enumeration); None if it cannot be written so."""
        variable = self.variables[name]
        shape, value = variable["shape"], variable["value"]
        weights, *parameters = variable["parameters"]
        given = variable["components"]
        kind = given[0]["distribution"]
        row = given[0]["vector"]
        if value is None or len(given) != 1 or len(shape) != (2 if row else 1) or shape[0] < 2 or size < 2:
            return None
        if row and kind not in WHOLE_VECTOR:
            return None
        if not row and kind not in SAME_PARAMETERS and kind not in SAME_PARAMETERS_DISCRETE and kind not in (
                "ExponentialRV", "GammaRV", "HalfNormalRV"):
            return None
        own = self.names[name]
        z = f"{own}_component"
        if z in self.taken:
            return None
        component = {"distribution": kind, "label": given[0]["label"], "shape": shape[:1] + [size] + shape[1:],
                     "parameters": parameters[given[0]["from"]:given[0]["to"]]}

        def write_allocation(indices):
            at = self.broadcast(weights, indices + [ROW])
            at[-1] = ROW
            text = self.whole_or_written(weights, at).text
            node = self.nodes[weights]
            known = node["kind"] == "constant" or (node["kind"] == "variable" and node["name"] in self.variables
                                                   and self.variables[node["name"]]["distribution"] == "DirichletRV")
            if not known and not re.fullmatch(r"\[[^\[].*\]", text):      # (ilike must know the number of values)
                raise NeedsNumber()
            return f"{self.target(z, indices)} ~ categorical({text})"

        def write_value(indices):
            allocation = Index(base=self.target(z, indices))
            return f"{self.target(own, indices, row)} ~ {self.distribution(component, indices + [allocation])}"

        try:
            lines = (self.statements(shape[:1], write_allocation, only_loops=True)
                     + self.statements(shape[:1], write_value, only_loops=True) + [f"integrate {z} with enumeration"])
        except (NeedsNumber, NotWhole, ConversionError):
            return None
        self.taken.add(z)
        return lines

    def mixture_of_matrix(self, shape, size, own, factor, write_term):
        """The same for a matrix of values, whose terms cannot have a third index: a node for each component's, and
        one for the largest of them, which is taken out of the sum."""
        terms = [self.new_name(f"{own}_term{k + 1}") for k in range(size)]
        top = self.new_name(f"{own}_largest")
        lines = []
        for k, t in enumerate(terms):
            lines += self.statements(shape, lambda at: f"{self.target(t, at)} <- {write_term(at + [Index(number=k + 1)])}",
                                     only_loops=True)

        def write_top(at):
            text = self.target(terms[0], at)
            for t in terms[1:]:
                text = f"max({text}, {self.target(t, at)})"
            return f"{self.target(top, at)} <- {text}"

        def write_factor(at):
            m = self.target(top, at)
            return f"factor {factor} += {m} + log({' + '.join(f'exp({self.target(t, at)} - {m})' for t in terms)})"

        return lines + self.statements(shape, write_top, only_loops=True) + self.statements(shape, write_factor, only_loops=True)

    def ordered_statements(self, name):
        """A vector that PyMC's transform keeps in increasing order: PyMC's density is that of its distribution, 0
        outside the order, and ilike's ordered(D, K) divides it by the probability of the order, 1 / K!."""
        variable = self.variables[name]
        kind, size = variable["distribution"], variable["shape"][0]
        positive = variable["ordered"]["positive"] and kind not in POSITIVE
        try:
            each = self.distribution(variable, [Index(base="@")])
        except NeedsNumber:
            each = "@"
        family = each.split("(")[0]
        if family not in ORDERED and "@" not in each:
            raise ConversionError(f"the distribution {variable['label']} of an ordered vector cannot be translated.")
        if "@" not in each and not positive:
            self.normalised.append((self.names[name], size))
            return [f"{self.names[name]} ~ ordered({each}, {size})"]
        # (different for each element, or cut at 0: a flat prior on the ordered vectors, and the density as a term)
        limit = "flat(0, Inf), " if positive or kind in POSITIVE else ""
        term = self.new_name(f"{self.names[name]}_density")
        self.beside.append(self.names[name])
        return [f"{self.names[name]} ~ ordered({limit}{size})"] + self.statements(variable["shape"], lambda indices: (
            f"factor {term} += " + self.log_density(kind, variable["label"], variable["parameters"], indices, self.target(self.names[name], indices),
                                                    [1.0] if limit else None)))

    def statements(self, shape, write, only_loops=False):
        """write(indices) for every element: in loops over as many of the axes as can be, the others written out."""
        too_many = 0
        for looped in itertools.product([True, False], repeat=len(shape)):
            numbered = [range(1, size + 1) for size, loop in zip(shape, looped) if not loop]
            if numbered and only_loops:
                break
            count = math.prod(len(n) for n in numbered)
            if count > LONGEST:
                too_many = too_many or count
                continue
            self.loops, head = [], ""
            for size, loop in zip(shape, looped):
                if loop:
                    self.loops.append(self.loop_name())
                    head += f"for ({self.loops[-1]} in 1:{size}) "
            try:
                lines = []
                for numbers in itertools.product(*numbered):
                    numbers, names = list(numbers), list(self.loops)
                    lines.append(head + write([Index(base=names.pop(0)) if loop else Index(number=numbers.pop(0))
                                               for loop in looped]))
                return lines
            except NeedsNumber:
                pass
            finally:
                self.loops = []
        if too_many:
            raise ConversionError(f"its {too_many} elements would have to be written one at a time: that is too many.")
        raise NeedsNumber()

    @staticmethod
    def target(name, indices, row=False):
        """An element of a variable, or with row a row of a matrix."""
        if row and not indices:
            return name
        return f"{name}[{', '.join(i.text for i in indices)}{', ' if row else ''}]" if indices else name

    def used(self):
        """The deterministics that the distributions and potentials read, directly or through others."""
        found, seen = set(), set()
        stack = [k for v in self.variables.values() for k in v["parameters"]] + list(self.potentials.values())
        while stack:
            k = stack.pop()
            if k in seen:
                continue
            seen.add(k)
            node = self.nodes[k]
            stack.extend(node.get("inputs", []))
            if node["kind"] in ("scan", "state"):
                stack.extend(k for state in self.scans[node["scan"]] for k in (state["initial"], state["value"]) if k is not None)
            stack.extend(e[1] for e in node.get("entries", []) if e[0] == "computed")
            if "input" in node:
                stack.append(node["input"])
            if node["kind"] == "variable" and node["name"] in self.deterministics:
                found.add(node["name"])
                stack.append(self.deterministics[node["name"]])
        return found

    def variable_statements(self, name):
        if name in self.covariances:
            return self.covariance_statements(name)
        variable = self.variables[name]
        shape, observed = variable["shape"], variable["value"] is not None
        if len(shape) > 2:
            raise ConversionError("variables with more than two dimensions cannot be translated.")
        if 0 in shape:
            raise ConversionError("a variable with no elements cannot be translated.")
        if variable["distribution"] == "GeometricRV" and not observed:
            raise ConversionError("a geometric distribution is translated for observed variables only.")
        if observed and variable["distribution"] == MIXTURE:
            self.data[self.names[name]] = (shape, self.constants[variable["value"]]["values"])
        if "truncation" in variable:
            return self.truncated_statements(name)
        if variable["distribution"] == MIXTURE:
            return self.mixture_statements(name)
        if "ordered" in variable:
            return self.ordered_statements(name)
        row = variable["distribution"] in WHOLE_VECTOR

        def write(indices):
            return f"{self.target(self.names[name], indices, row)} ~ {self.distribution(variable, indices)}"

        lines = self.statements(shape[:-1] if row else shape, write)
        if observed:
            c = self.constants[variable["value"]]
            shift = self.shift(name)
            self.data[self.names[name]] = (shape, [v - shift for v in c["values"]])
        return lines

    def deterministic_statements(self, name):
        k = self.deterministics[name]
        shape = self.nodes[k]["shape"]
        if len(shape) > 2 or 0 in shape:
            self.in_place.add(name)
            return []
        try:
            return self.statements(shape, lambda indices: f"{self.target(self.names[name], indices)} <- "
                                                          f"{self.element(k, indices).text}", only_loops=True)
        except (NeedsNumber, OnlyWhole):      # a node of the file is defined by one expression in its loops' indices
            self.in_place.add(name)
            return []

    def potential_statements(self, name):
        k = self.potentials[name]
        return self.statements(self.nodes[k]["shape"],
                               lambda indices: f"factor {self.names[name]} += {self.element(k, indices).text}")

    def without_nuts(self, parameters):
        """Why nuts cannot move the parameters, or None."""
        if any(v["distribution"] in DISCRETE for v in parameters):
            return "some parameters are discrete, which nuts cannot move"
        if any(v["distribution"] == "MvStudentTRV" and self.nodes[v["parameters"][0]]["kind"] != "constant"
               for v in self.variables.values()):
            return "the gradient of mvt in its degrees of freedom, which nuts needs, is not available"
        if any(v["distribution"] == LKJ and self.nodes[v["parameters"][0]]["kind"] != "constant" for v in parameters):
            return "the gradient of lkj in its parameter, which nuts needs, is not available"
        return None

    def data_text(self, name, shape, values):
        for v in values:
            if isinstance(v, float) and not math.isfinite(v):
                raise ConversionError(f"the data {name} have missing or infinite values.")
        if not shape:
            return f"  {name} = {number_text(values[0])}"
        texts = [number_text(v) for v in values]
        if len(shape) == 2:
            texts = ["[" + ", ".join(texts[r * shape[1]:(r + 1) * shape[1]]) + "]" for r in range(shape[0])]
        return f"  {name} = [{', '.join(texts)}]"

    def translate(self, ilike_version=None, data_apart=None):
        used, notes, model = self.used(), [], []
        left_out = [n for n in self.description["order"] if n in self.deterministics and n not in used and n not in self.same]
        for name in self.description["order"]:
            if name in left_out or name in self.same:
                continue
            try:
                if name in self.variables:
                    model += self.variable_statements(name)
                elif name in self.potentials:
                    model += self.potential_statements(name)
                else:
                    model += self.deterministic_statements(name)
            except ConversionError as e:
                raise ConversionError(f"{name}: {e}") from None
        # (the two parts of partly missing data put together again)
        left_out = [n for n in left_out if f"{n}_unobserved" not in self.variables]
        if left_out:
            notes.append(f"left out, since no distribution of the model reads them: {', '.join(left_out)}.")
        if self.potentials:
            notes.append(f"the model has terms added by pm.Potential ({', '.join(self.potentials)}), so its density is not "
                         "normalised: an estimate of the evidence includes their unknown normalising constant.")
        parameters = [v for v in self.description["variables"] if v["value"] is None]
        flat = [v["name"] for v in parameters if v["distribution"] in ("FlatRV", "HalfFlatRV")]
        if flat:
            notes.append(f"the flat prior of {', '.join(flat)} is improper: give MCMC initial values, and do not compare the "
                         "evidence with that of another model.")
        if self.mixed:
            notes.append(f"{', '.join(self.mixed)}: a flat prior, with the mixture's density as a term of the model, so give MCMC "
                         "initial values.")
        if self.beside_limits:
            notes.append(f"{', '.join(self.beside_limits)}: a prior that is flat between the limits, with the density as a term of the "
                         "model, so give MCMC initial values.")
        if self.beside:
            notes.append(f"{', '.join(self.beside)}: a flat prior on the increasing vectors, with the density as a term of the "
                         "model, so give MCMC initial values, in increasing order.")
        names = [n for v in parameters for n in self.covariances.get(v["name"], [self.names[v["name"]]])]
        # the elements of a Cholesky factor that are read, before the first statement that reads one
        nodes = []
        for node, line in reversed(self.factor_nodes.values()):
            if any(re.search(rf"\b{node}\b", other) for other in model + nodes):
                nodes.insert(0, line)
        if nodes:
            own = [node for node, _ in self.factor_nodes.values()]
            first = next(i for i, line in enumerate(model) if any(re.search(rf"\b{node}\b", line) for node in own))
            model[first:first] = nodes
        # (likewise the matrices with a node of their own)
        for own, lines in reversed(self.matrix_lines):      # (a later one may read an earlier one)
            reads = re.compile(rf"\b({'|'.join(own)})\b")
            first = next((i for i, other in enumerate(model) if reads.search(other)), None)
            if first is not None:
                model[first:first] = lines
        out = [f"// ilike-version: {ilike_version}"] if ilike_version else []
        out.append("// converted from PyMC by convert_pymc_model()")
        # (a loop given up for separate statements may have named data that nothing reads)
        read = set(re.findall(r"\w+", " ".join(model)))
        self.data = {name: d for name, d in self.data.items() if name in read}
        in_file = set(self.data) | {self.names[n] for n in self.description["order"] if n not in left_out}
        renamed = [f"{a} is {b}" for a, b in self.renamed if b in in_file]
        for v in parameters:
            if v["name"] in self.covariances:
                out.append("// {}, the Cholesky factor of a covariance matrix, is written as its correlations {} and standard "
                           "deviations {}".format(v["name"], *self.covariances[v["name"]]).replace("\n", " "))
            elif v["distribution"] == "DiscreteUniformRV" and self.shift(v["name"]):
                shift, name = self.shift(v["name"]), self.names[v["name"]]
                out.append(f"// {name} counts from 1: PyMC's value is {name} {'+' if shift > 0 else '-'} {abs(shift)}")
        for name, size in self.normalised:
            out.append(f"// {name}: ordered() is normalised, so this density is {size}! times PyMC's (the posterior is the same)")
        if renamed:
            out.append("// renamed: " + "; ".join(renamed).replace("\n", " "))
        if self.data:
            if data_apart is not None:      # (given back, for the caller to write in a file)
                data_apart.update(self.data)
                out.append("//@data@//")
            else:
                out += ["data {"] + [self.data_text(n, *d) for n, d in self.data.items()] + ["}"]
        out += ["model {"] + ["  " + line for line in model] + ["}"]
        reason = self.without_nuts(parameters)
        if reason:
            out.append(f"// (no algorithm section: {reason})")
        elif parameters:
            out += ["algorithm mcmc {",
                    f"  move m = nuts([{', '.join(names)}], step = 0.1, adapt = dual_averaging(until = iterations(1000), mass = diagonal))",
                    "  termination = iterations(3000)", "}"]
        return "\n".join(out), notes


def translate(description, ilike_version=None, data_apart=None):
    """The text in the ilike language, and notes on what was left out.

    With a dictionary for data_apart, the data go there (name -> (shape, values, last index fastest)), and a mark in
    the text says where their section goes.
    """
    try:
        return Translator(description).translate(ilike_version, data_apart)
    except RecursionError:
        raise ConversionError("an expression of the model is nested too deeply to be written out.") from None


def translate_names(description):
    """The name in the ilike file of each variable and deterministic of the model."""
    return Translator(description).names
