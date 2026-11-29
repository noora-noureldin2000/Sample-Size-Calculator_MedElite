import math
from statistics import NormalDist
from typing import Dict, Optional, Any
from dataclasses import dataclass

try:  # package import
    from . import exact_methods as exact
except ImportError:  # direct script-style import
    import exact_methods as exact

_NORMAL = NormalDist()


@dataclass
class SampleSizeParams:
    alpha: float = 0.05
    beta: float = 0.2
    dropout_rate: float = 0.2

    @property
    def power(self) -> float:
        """Power is derived from beta so the two can never drift apart."""
        return 1.0 - self.beta

    @power.setter
    def power(self, value: float) -> None:
        self.beta = 1.0 - value


class SampleSizeCalculator:
    def get_z_value(self, alpha: float, two_sided: bool = True) -> float:
        """Exact normal critical value (no lookup-table rounding)."""
        if not 0 < alpha < 1:
            raise ValueError("alpha must be between 0 and 1.")
        p = 1 - (alpha / 2 if two_sided else alpha)
        return _NORMAL.inv_cdf(p)

    def get_z_beta(self, beta: float) -> float:
        if not 0 < beta < 1:
            raise ValueError("beta must be between 0 and 1.")
        return _NORMAL.inv_cdf(1 - beta)

    def adjust_for_dropout(self, n: int, dropout_rate: float) -> int:
        return math.ceil(n / (1 - dropout_rate))

    def diagnostic_accuracy(self, sensitivity: float, specificity: float,
                          prevalence: float, precision: float, params: SampleSizeParams) -> Dict[str, Any]:
        z_alpha = self.get_z_value(params.alpha)

        n_sens = (z_alpha**2 * sensitivity * (1 - sensitivity)) / (precision**2)
        n_total_sens = n_sens / prevalence if prevalence > 0 else n_sens

        n_spec = (z_alpha**2 * specificity * (1 - specificity)) / (precision**2)
        n_total_spec = n_spec / (1 - prevalence) if prevalence < 1 else n_spec

        n_total_theoretical = max(n_total_sens, n_total_spec)
        n_total = math.ceil(n_total_theoretical)
        n_adjusted = self.adjust_for_dropout(n_total, params.dropout_rate)

        return {
            "theoretical": n_total,
            "adjusted": n_adjusted,
            "details": {
                "based_on_sensitivity": math.ceil(n_total_sens),
                "based_on_specificity": math.ceil(n_total_spec)
            }
        }

    def cohort_two_arm(self, p1: float, p2: float, params: SampleSizeParams) -> Dict[str, int]:
        result = exact.two_proportions(
            p1, p2, ratio=1.0, power=params.power, alpha=params.alpha
        )
        n_per_group = result["n1"]
        n_adjusted = self.adjust_for_dropout(n_per_group, params.dropout_rate)

        return {
            "theoretical_per_group": n_per_group,
            "adjusted_per_group": n_adjusted,
            "total_adjusted": n_adjusted * 2
        }

    def rct_two_arm_binary(self, p1: float, p2: float, params: SampleSizeParams) -> Dict[str, int]:
        return self.cohort_two_arm(p1, p2, params)

    def rct_two_arm_continuous(self, mean_diff: float, sd: float, params: SampleSizeParams) -> Dict[str, int]:
        d = abs(mean_diff) / sd
        result = exact.superiority_effect_size(
            d=d, ratio=1.0, power=params.power, alpha=params.alpha
        )
        n_per_group = result["n1"]
        n_adjusted = self.adjust_for_dropout(n_per_group, params.dropout_rate)

        return {
            "theoretical_per_group": n_per_group,
            "adjusted_per_group": n_adjusted,
            "total_adjusted": n_adjusted * 2
        }

    def single_arm_trial(self, p_expected: float, p_target: float, params: SampleSizeParams) -> Dict[str, int]:
        z_alpha = self.get_z_value(params.alpha)
        denominator = (p_expected - p_target) ** 2 if p_expected != p_target else 0.0001
        n = math.ceil((z_alpha ** 2 * p_expected * (1 - p_expected)) / denominator)
        n_adjusted = self.adjust_for_dropout(n, params.dropout_rate)

        return {
            "theoretical": n,
            "adjusted": n_adjusted
        }

    def prognosis_model(self, num_vars: int, event_rate: float, epv: int = 10, params: SampleSizeParams = None) -> Dict[str, int]:
        if params is None:
            params = SampleSizeParams()

        min_events = num_vars * epv
        n_total = math.ceil(min_events / event_rate) if event_rate > 0 else 0
        n_adjusted = self.adjust_for_dropout(n_total, params.dropout_rate)

        return {
            "theoretical": n_total,
            "adjusted": n_adjusted,
            "min_events": min_events
        }


def calculate_sample_size(study_type: str, **kwargs) -> Dict[str, Any]:
    calculator = SampleSizeCalculator()

    # ``power`` takes precedence over ``beta`` when supplied so callers can use
    # the conventional 0.80 / 0.90 / 0.95 wording.
    power = kwargs.get("power")
    if power is not None:
        beta = 1.0 - power
    else:
        beta = kwargs.get("beta", 0.2)

    params = SampleSizeParams(
        alpha=kwargs.get('alpha', 0.05),
        beta=beta,
        dropout_rate=kwargs.get('dropout_rate', 0.2),
    )

    try:
        if study_type == "diagnostic":
            return calculator.diagnostic_accuracy(
                sensitivity=kwargs.get('sensitivity', 0.8),
                specificity=kwargs.get('specificity', 0.8),
                prevalence=kwargs.get('prevalence', 0.5),
                precision=kwargs.get('precision', 0.05),
                params=params
            )

        elif study_type in ["efficacy", "intervention", "rct"]:
            design = kwargs.get('design_type', 'rct')
            outcome_type = kwargs.get('outcome_type', 'binary')

            if design == 'single_arm':
                return calculator.single_arm_trial(
                    p_expected=kwargs.get('p_expected', 0.7),
                    p_target=kwargs.get('p_target', 0.5),
                    params=params
                )
            elif outcome_type == 'continuous':
                return calculator.rct_two_arm_continuous(
                    mean_diff=kwargs.get('mean_diff', 1.0),
                    sd=kwargs.get('sd', 1.0),
                    params=params
                )
            else:
                return calculator.rct_two_arm_binary(
                    p1=kwargs.get('p1', 0.6),
                    p2=kwargs.get('p2', 0.4),
                    params=params
                )

        elif study_type in ["etiology", "cohort"]:
            return calculator.cohort_two_arm(
                p1=kwargs.get('p1', 0.15),
                p2=kwargs.get('p2', 0.05),
                params=params
            )

        elif study_type == "prognosis":
            if kwargs.get('model_building', False):
                return calculator.prognosis_model(
                    num_vars=kwargs.get('num_vars', 5),
                    event_rate=kwargs.get('event_rate', 0.3),
                    params=params
                )
            else:
                return calculator.cohort_two_arm(
                    p1=kwargs.get('p1', 0.4),
                    p2=kwargs.get('p2', 0.2),
                    params=params
                )

        else:
            return {"error": f"Unknown study type: {study_type}"}

    except Exception as e:
        return {"error": str(e)}


if __name__ == "__main__":
    print(calculate_sample_size("diagnostic", sensitivity=0.85, specificity=0.90, prevalence=0.3))
