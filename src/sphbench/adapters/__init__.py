from abc import ABC, abstractmethod
from importlib.metadata import entry_points


class SolverAdapter(ABC):
    """Adapters own native I/O. Metrics, previews and Review read the standard trajectory."""
    solver_id: str

    @abstractmethod
    def capabilities(self):
        """Return boolean feature flags, including native_audit, density and emitter_outflow."""

    @abstractmethod
    def check_available(self):
        """Return version / hardware metadata, or raise with the actual dependency failure."""

    @abstractmethod
    def prepare_input(self, bundle, work):
        """Translate a validated immutable bundle, reject unsupported physics, and preflight."""

    @abstractmethod
    def run(self, bundle, work, run_dir, *, timeout_s=None):
        """Advance the complete physical window; retain logs, timings and native outputs."""

    @abstractmethod
    def export_standard_trajectory(self, bundle, work, run_dir):
        """Write standard_trajectory with sphbench.trajectory.write_trajectory."""

    def run_audit(self, bundle, work, run_dir):
        from ..metrics import endpoint_audit
        return endpoint_audit(run_dir)

    def last_accepted_time(self, bundle, work, run_dir):
        from ..trajectory import Trajectory
        folder = run_dir / "standard_trajectory"
        return float(Trajectory(folder).t[-1]) if folder.is_dir() else None


def adapters(paths):
    from .native import Native
    result = {f"sphipc_{b}": Native(paths, b) for b in ("cpu", "cuda")}
    for provider in entry_points(group="sphbench.adapters"):
        if provider.name in result:
            raise ValueError(f"Duplicate adapter {provider.name}")
        result[provider.name] = provider.load()(paths)
    return result
