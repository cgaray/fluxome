"""Constraint-based metabolic modeling, backed by the fluxome Rust crate.

    import fluxome

    model = fluxome.read("e_coli_core.json")
    sol = model.fba()
    print(sol.objective, sol["EX_glc__D_e"])        # 0.8739..., -10.0
    ranges = model.fva(["PGI", "PFK"], fraction=0.9)
    lethal = [d.id for d in model.deletions().lethal()]
    acetate = model.envelope("EX_ac_e", points=5).to_pandas()
    medium = model.minimal_medium(growth=0.1)        # {exchange id: uptake}

Unknown ids raise ``KeyError`` with the closest id; a model without an
optimum raises ``Infeasible`` or ``Unbounded`` (both ``SolverError``).
"""

from ._fluxome import (
    Deletion,
    DeletionResult,
    DfbaResult,
    EnvelopePoint,
    EnvelopeResult,
    Exchange,
    Expression,
    Finding,
    FvaResult,
    Gene,
    GimmeResult,
    ImatResult,
    Infeasible,
    Medium,
    Metabolite,
    Model,
    PhasePlaneResult,
    PhasePoint,
    QualityReport,
    Reaction,
    Samples,
    Solution,
    SolverError,
    Summary,
    Unbounded,
    View,
    __version__,
    default_solver,
    read,
    set_default_solver,
    solvers,
    steadycom,
)

__all__ = [
    "Deletion",
    "DeletionResult",
    "DfbaResult",
    "EnvelopePoint",
    "EnvelopeResult",
    "Exchange",
    "Expression",
    "Finding",
    "FvaResult",
    "Gene",
    "GimmeResult",
    "ImatResult",
    "Infeasible",
    "Medium",
    "Metabolite",
    "Model",
    "PhasePlaneResult",
    "PhasePoint",
    "QualityReport",
    "Reaction",
    "Samples",
    "Solution",
    "SolverError",
    "Summary",
    "Unbounded",
    "View",
    "__version__",
    "default_solver",
    "read",
    "set_default_solver",
    "solvers",
    "steadycom",
]
