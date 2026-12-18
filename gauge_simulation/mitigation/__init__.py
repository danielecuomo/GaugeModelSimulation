r"""Readout-error mitigation for the one-step estimators.

Model
-----
Every measured classical bit has an independent assignment error, set by the
physical qubit it was read from: :math:`e^{0}_q=P(1\,|\,0)` (IBM property
``prob_meas1_prep0``) and :math:`e^{1}_q=P(0\,|\,1)` (``prob_meas0_prep1``).
In signs :math:`y=1-2\,\mathrm{bit}`,

.. math::

   \mathbb E[\tilde y\,|\,y]=\alpha_q+\lambda_q y,\qquad
   \lambda_q=1-e^{0}_q-e^{1}_q,\qquad \alpha_q=e^{1}_q-e^{0}_q .

The mitigated sign :math:`\hat y=(\tilde y-\alpha_q)/\lambda_q` satisfies
:math:`\mathbb E[\hat y\,|\,y]=y`. For distinct bits the errors are
independent given the true outcomes, so every product of distinct bits is
estimated without bias: :math:`\mathbb E[\prod_{i\in S}\hat y_i]=\mathbb
E[\prod_{i\in S}y_i]`. All one-step estimators are such products, or sums of
them: the per-term correlators :math:`s_bz_uz_v` and :math:`s_vx_v`, the
cycle fluxes, the direct energy, and the class probabilities through their
flux moments (a product of fluxes reduces to one product over the symmetric
difference of the cycles, because :math:`s_b^2=1`). Each shot gives one
mitigated value, so the standard errors are the usual sample standard errors.
The price is variance: a product of :math:`k` bits is inflated by about
:math:`\prod_i\lambda_i^{-1}`.

Limits: errors that depend on the state of other qubits (crosstalk), on
earlier measurements, or that change the state instead of the report are not
in this model. Mid-circuit and terminal readout of one qubit share its
parameters.
"""

from __future__ import annotations

from .correlations import (
    FLIP_CORRELATION_COLUMNS,
    calibration_flip_correlations,
    holm_adjusted,
)
from .mitigator import ReadoutMitigator, measured_qubits
from .mitigator import ReadoutSource as ReadoutSource  # type alias, kept out of __all__
from .models import (
    CALIBRATION_PREPARATIONS,
    SNAPSHOT_FIELDS,
    ReadoutCalibration,
    ReadoutErrors,
    _little_endian_bit_matrix as _little_endian_bit_matrix,
    is_simulated_backend_name,
)

__all__ = [
    "CALIBRATION_PREPARATIONS",
    "FLIP_CORRELATION_COLUMNS",
    "SNAPSHOT_FIELDS",
    "ReadoutCalibration",
    "ReadoutErrors",
    "ReadoutMitigator",
    "calibration_flip_correlations",
    "holm_adjusted",
    "is_simulated_backend_name",
    "measured_qubits",
]
