"""The ilike language from the description of a PyMC model (see export).

PyMC's operations are on whole arrays and ilike's statements are on elements,
so each expression is written for one element: `element(node, indices)` follows
the indices down through the expression. A statement on a vector is written as
a loop when every index can be written in terms of the loop's, and otherwise
one element at a time.
"""
import math
import re
import unicodedata


class ConversionError(ValueError):
    """The model has something that cannot be translated."""


class NeedsNumber(Exception):
    """An index must be a known number here, not a loop's index."""


LONGEST = 1000           # elements written one at a time, or terms of a sum
LONGEST_TEXT = 20000     # characters in one expression
RESERVED = {"for", "Inf", "true", "false"}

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

    def __init__(self, text, binds=ATOM, number=None):
        if len(text) > LONGEST_TEXT:
            raise ConversionError("an expression of the model is too long to write out for each element.")
        self.text, self.binds, self.number = text, binds, number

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


class Translator:
    def __init__(self, description):
        self.description = description
        self.nodes = description["nodes"]
        self.constants = [dict(c, values=[float(v) if isinstance(v, str) else v for v in c["values"]])
                          for c in description["constants"]]
        self.variables = {v["name"]: v for v in description["variables"]}
        self.deterministics = description["deterministics"]
        self.in_place = set()        # deterministics written where they are used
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
        return Text(f"{self.data_name(k)}[{', '.join(i.text for i in indices)}]")

    # --- indices ---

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
        text = self.names[name]
        if indices:
            text += f"[{', '.join(i.text for i in indices)}]"
        if name in self.variables and self.variables[name]["distribution"] == "GeometricRV":
            return Text(f"{text} + 1", SUM)      # written in the file as the failures before the success
        return Text(text)

    def element_axes(self, node, indices):
        inner = [ONE] * len(self.nodes[node["input"]]["shape"])
        for axis, index in zip(node["order"], indices):
            if axis is not None:
                inner[axis] = index
        return self.element(node["input"], inner)

    def element_broadcast(self, node, indices):
        return self.element(node["input"], self.broadcast(node["input"], indices))

    def element_reshape(self, node, indices):
        if any(i.number is None for i in indices):
            raise NeedsNumber()
        k, inner = self.position(node["shape"], indices), []
        for size in reversed(self.nodes[node["input"]]["shape"]):
            inner.insert(0, Index(number=k % size + 1))
            k //= size
        return self.element(node["input"], inner)

    def element_index(self, node, indices):
        arrays = [a for a, e in enumerate(node["entries"]) if e[0] == "array"]
        # a number beside an array is an array with one value, for the order of the axes
        beside = [a for a, e in enumerate(node["entries"]) if e[0] != "slice"] if arrays else []
        if arrays and beside != list(range(beside[0], beside[-1] + 1)):
            raise ConversionError("an index with arrays on separate axes cannot be translated.")
        rank = max((len(self.constants[node["entries"][a][1]]["shape"]) for a in arrays), default=0)
        shared, inner, position = None, [], 0
        for entry in node["entries"]:
            if entry[0] == "at":
                if arrays and shared is None:
                    shared = indices[position:position + rank]
                    position += rank
                inner.append(Index(number=entry[1] + 1))
            elif entry[0] == "slice":
                inner.append(self.sliced(indices[position], entry[1], entry[2]))
                position += 1
            else:
                if shared is None:
                    shared = indices[position:position + rank]
                    position += rank
                shape = self.constants[entry[1]]["shape"]
                own = shared[rank - len(shape):]
                inner.append(self.looked_up(entry[1], [ONE if size == 1 else i for size, i in zip(shape, own)]))
        return self.element(node["input"], inner)

    def element_stack(self, node, indices):
        if indices[0].number is None:
            raise NeedsNumber()
        return self.element(node["inputs"][indices[0].number - 1], [])

    def element_join(self, node, indices):
        axis, at = node["axis"], indices[node["axis"]].number
        if at is None:
            raise NeedsNumber()
        for k in node["inputs"]:
            size = self.nodes[k]["shape"][axis]
            if at <= size:
                return self.element(k, indices[:axis] + [Index(number=at)] + indices[axis + 1:])
            at -= size
        raise AssertionError("an index beyond a join's end")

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

    def whole_vector(self, k):
        """The name of a vector (a variable or a node of the file) that a one-column matrix holds, or None."""
        node = self.nodes[k]
        if node["kind"] == "axes" and node["order"] == [0, None]:
            inner = self.nodes[node["input"]]
            if inner["kind"] == "variable" and inner["name"] not in self.in_place and self.variables.get(
                    inner["name"], {"distribution": ""})["distribution"] != "GeometricRV":
                return self.names[inner["name"]]
        return None

    def element_product(self, node, indices):
        left, right = node["inputs"]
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
        a = [self.element(k, self.broadcast(k, indices)) for k in node["inputs"]]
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
        if name in ("Identity", "Second", "Cast"):
            return a[-1]
        if name in FUNCTIONS:
            return Text(f"{FUNCTIONS[name]}({', '.join(x.text for x in a)})")
        raise ConversionError(f"the function {name} cannot be translated.")

    def element_unknown(self, node, indices):
        raise ConversionError(f"{node['operation']} cannot be translated.")

    # --- statements ---

    def rate(self, k, indices):
        """One over a scale: PyMC stores scales where ilike takes rates."""
        node = self.nodes[k]
        while node["kind"] in ("axes", "broadcast"):
            if node["kind"] == "broadcast":
                k, indices = node["input"], self.broadcast(node["input"], indices)
            else:
                inner = [ONE] * len(self.nodes[node["input"]]["shape"])
                for axis, index in zip(node["order"], indices):
                    if axis is not None:
                        inner[axis] = index
                k, indices = node["input"], inner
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
        """The right-hand side of a variable's statement, for one element."""
        kind, parameters = variable["distribution"], variable["parameters"]

        def at(j):
            return self.element(parameters[j], self.broadcast(parameters[j], indices))

        def rate(j):
            return self.rate(parameters[j], self.broadcast(parameters[j], indices))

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
        elif kind in ("FlatRV", "HalfFlatRV"):
            raise ConversionError("an improper flat prior has no counterpart in ilike: give the variable a proper one.")
        else:
            raise ConversionError(f"the distribution {variable['label']} cannot be translated.")
        return f"{name}({', '.join(a.text for a in arguments)})"

    def statements(self, name, shape, write):
        """The statement on a scalar, or a loop, or one statement for each element of a vector."""
        if not shape:
            return [f"{name} {write([])}"]
        self.loops = [self.loop_name()]
        index = Index(base=self.loops[0])
        try:
            return [f"for ({index.base} in 1:{shape[0]}) {name}[{index.base}] {write([index])}"]
        finally:
            self.loops = []

    def used(self):
        """The deterministics that the distributions read, directly or through others."""
        found, seen = set(), set()
        stack = [k for v in self.variables.values() for k in v["parameters"]]
        while stack:
            k = stack.pop()
            if k in seen:
                continue
            seen.add(k)
            node = self.nodes[k]
            stack.extend(node.get("inputs", []))
            if "input" in node:
                stack.append(node["input"])
            if node["kind"] == "variable" and node["name"] in self.deterministics:
                found.add(node["name"])
                stack.append(self.deterministics[node["name"]])
        return found

    def variable_statements(self, name):
        variable = self.variables[name]
        shape, observed = variable["shape"], variable["value"] is not None
        if len(shape) > 1:
            raise ConversionError("variables with more than one dimension cannot be translated yet.")
        if 0 in shape:
            raise ConversionError("a variable with no elements cannot be translated.")
        if variable["distribution"] == "GeometricRV" and not observed:
            raise ConversionError("a geometric distribution is translated for observed variables only.")

        def write(indices):
            return "~ " + self.distribution(variable, indices)

        try:
            lines = self.statements(self.names[name], shape, write)
        except NeedsNumber:
            if shape[0] > LONGEST:
                raise ConversionError(
                    f"its {shape[0]} elements would have to be written one at a time: that is too many.") from None
            lines = [f"{self.names[name]}[{k}] {write([Index(number=k)])}" for k in range(1, shape[0] + 1)]
        if observed:
            c = self.constants[variable["value"]]
            shift = 1 if variable["distribution"] == "GeometricRV" else 0
            self.data[self.names[name]] = (shape, [v - shift for v in c["values"]])
        return lines

    def deterministic_statements(self, name):
        k = self.deterministics[name]
        shape = self.nodes[k]["shape"]
        if len(shape) > 1 or 0 in shape:
            self.in_place.add(name)
            return []
        try:
            return self.statements(self.names[name], shape, lambda indices: "<- " + self.element(k, indices).text)
        except NeedsNumber:      # a node of the file is defined by one expression in its loop's index
            self.in_place.add(name)
            return []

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

    def translate(self, ilike_version=None):
        used, notes, model = self.used(), [], []
        left_out = [n for n in self.description["order"] if n in self.deterministics and n not in used]
        for name in self.description["order"]:
            if name in left_out:
                continue
            try:
                if name in self.variables:
                    model += self.variable_statements(name)
                else:
                    model += self.deterministic_statements(name)
            except ConversionError as e:
                raise ConversionError(f"{name}: {e}") from None
        # (the two parts of partly missing data put together again)
        left_out = [n for n in left_out if f"{n}_unobserved" not in self.variables]
        if left_out:
            notes.append(f"left out, since no distribution of the model reads them: {', '.join(left_out)}.")
        parameters = [v for v in self.description["variables"] if v["value"] is None]
        names = [self.names[v["name"]] for v in parameters]
        out = [f"// ilike-version: {ilike_version}"] if ilike_version else []
        out.append("// converted from PyMC by convert_pymc_model()")
        # (a loop given up for separate statements may have named data that nothing reads)
        read = set(re.findall(r"\w+", " ".join(model)))
        self.data = {name: d for name, d in self.data.items() if name in read}
        in_file = set(self.data) | {self.names[n] for n in self.description["order"] if n not in left_out}
        renamed = [f"{a} is {b}" for a, b in self.renamed if b in in_file]
        if renamed:
            out.append("// renamed: " + "; ".join(renamed).replace("\n", " "))
        if self.data:
            out += ["data {"] + [self.data_text(n, *d) for n, d in self.data.items()] + ["}"]
        out += ["model {"] + ["  " + line for line in model] + ["}"]
        if any(v["distribution"] in SAME_PARAMETERS_DISCRETE for v in parameters):
            out.append("// (no algorithm section: some parameters are discrete, which nuts cannot move)")
        elif parameters:
            out += ["algorithm mcmc {",
                    f"  move m = nuts([{', '.join(names)}], step = 0.1, adapt = dual_averaging(until = iterations(1000)))",
                    "  termination = iterations(3000)", "}"]
        return "\n".join(out), notes


def translate(description, ilike_version=None):
    """The text in the ilike language, and notes on what was left out."""
    try:
        return Translator(description).translate(ilike_version)
    except RecursionError:
        raise ConversionError("an expression of the model is nested too deeply to be written out.") from None


def translate_names(description):
    """The name in the ilike file of each variable and deterministic of the model."""
    return Translator(description).names
