Algebraic reduction of the biogeochemistry system
=================================================

At every unfrozen timestep, SMEW solves a coupled system of 16 nonlinear
algebraic equations for aqueous speciation, inorganic carbon partitioning,
alkalinity balance, and Gaines–Thomas cation exchange.

This page shows how the 16-equation system in
:func:`smew.equations.biogeochem_residual` reduces **analytically, without any
approximation**, to a 2-unknown system in :math:`(\ln H, \ln r)`
(:func:`smew.equations.biogeochem_reduced_residual` and
:func:`smew.equations.biogeochem_reduced_to_full`) with a unique physical root.

1. The full 16-equation system
------------------------------

Let :math:`M = 1000\,n Z_r` denote the total pore volume per square metre
(:math:`\mathrm{L\,m^{-2}}`) and :math:`N = 1000\,n Z_r s = M s` the
soil-water volume per square metre (:math:`\mathrm{L\,m^{-2}}`), where
:math:`n` is porosity, :math:`Z_r` is soil depth, and :math:`s \in (0, 1]`
is relative soil moisture. At the current timestep, total alkalinity
:math:`\mathrm{Alk}_{\mathrm{tot}} \in \mathbb{R}` is a fixed real parameter,
all element inventories (:math:`\mathrm{IC}_{\mathrm{tot}},
\mathrm{Al}_{\mathrm{tot}}, \mathrm{Mg}_{\mathrm{tot}},
\mathrm{Ca}_{\mathrm{tot}}, \mathrm{Na}_{\mathrm{tot}},
\mathrm{K}_{\mathrm{tot}}`) are non-negative, and the cation exchange capacity
:math:`\mathrm{CEC}_{\mathrm{tot}} > 0`, unit factor
:math:`\mathrm{conv}_{\mathrm{Al}} > 0`, and all equilibrium constants
(:math:`k_1, k_2, k_H, k_w`, aluminium hydrolysis constants
:math:`K_1, K_2, K_3, K_4`, and Gaines–Thomas exchange constants
:math:`K_{\mathrm{Ca,Al}}, K_{\mathrm{Ca,Mg}}, K_{\mathrm{Ca,Na}},
K_{\mathrm{Ca,K}}, K_{\mathrm{Ca,H}}`) are positive.

The 16 unknowns in ``biogeochem_residual`` are

.. math::

   \mathbf{p} = \big(
      \mathrm{Alk},\; \mathrm{CO}_{2,w},\; H,\; R_{\mathrm{alk}},\;
      \mathrm{Al}_w,\; \mathrm{Al},\; \mathrm{Mg},\; \mathrm{Ca},\;
      \mathrm{Na},\; \mathrm{K},\;
      f_{\mathrm{Al}},\; f_{\mathrm{Mg}},\; f_{\mathrm{Na}},\;
      f_{\mathrm{K}},\; f_H,\; f_{\mathrm{Ca}}
   \big).

Matching ``out[0]`` through ``out[15]`` in ``src/smew/equations.py``, the
16 equilibrium and mass-balance equations are:

.. math::
   :label: eq-alk-bal

   (\mathrm{Alk}_{\mathrm{tot}} - R_{\mathrm{alk}}) - \mathrm{Alk}\cdot N = 0

.. math::
   :label: eq-ic-bal

   \mathrm{IC}_{\mathrm{tot}}
   - \left[\mathrm{CO}_{2,w}\left(1 + \frac{k_1}{H} + \frac{k_1 k_2}{H^2}\right) s
           + \frac{\mathrm{CO}_{2,w}}{k_H}(1 - s)\right] M = 0

.. math::
   :label: eq-alk-def

   \frac{k_1\,\mathrm{CO}_{2,w}}{H}
   + \frac{2 k_1 k_2\,\mathrm{CO}_{2,w}}{H^2}
   - H + \frac{k_w}{H} - \mathrm{Alk} = 0

.. math::
   :label: eq-ralk-def

   R_{\mathrm{alk}}
   - (f_{\mathrm{Mg}} + f_{\mathrm{Ca}} + f_{\mathrm{Na}} + f_{\mathrm{K}})\,\mathrm{CEC}_{\mathrm{tot}} = 0

.. math::
   :label: eq-al-bal

   \mathrm{Al}_w\,N
   + \frac{f_{\mathrm{Al}}}{3}\,\mathrm{CEC}_{\mathrm{tot}}\,\mathrm{conv}_{\mathrm{Al}}
   - \mathrm{Al}_{\mathrm{tot}} = 0

.. math::
   :label: eq-al-spec

   \mathrm{Al}
   - \frac{H^4}{H^4 + H^3 K_1 + H^2 K_1 K_2 + H K_1 K_2 K_3 + K_1 K_2 K_3 K_4}\,\mathrm{Al}_w = 0

.. math::
   :label: eq-mg-bal

   \mathrm{Mg}\,N + \frac{f_{\mathrm{Mg}}}{2}\,\mathrm{CEC}_{\mathrm{tot}} - \mathrm{Mg}_{\mathrm{tot}} = 0

.. math::
   :label: eq-ca-bal

   \mathrm{Ca}\,N + \frac{f_{\mathrm{Ca}}}{2}\,\mathrm{CEC}_{\mathrm{tot}} - \mathrm{Ca}_{\mathrm{tot}} = 0

.. math::
   :label: eq-na-bal

   \mathrm{Na}\,N + f_{\mathrm{Na}}\,\mathrm{CEC}_{\mathrm{tot}} - \mathrm{Na}_{\mathrm{tot}} = 0

.. math::
   :label: eq-k-bal

   \mathrm{K}\,N + f_{\mathrm{K}}\,\mathrm{CEC}_{\mathrm{tot}} - \mathrm{K}_{\mathrm{tot}} = 0

.. math::
   :label: eq-gt-al

   f_{\mathrm{Al}} - \frac{\mathrm{Al}}{\mathrm{conv}_{\mathrm{Al}}}
   \left(\frac{f_{\mathrm{Ca}}^3}{K_{\mathrm{Ca,Al}}\,\mathrm{Ca}^3}\right)^{1/2} = 0

.. math::
   :label: eq-gt-mg

   f_{\mathrm{Mg}} - \mathrm{Mg}\left(\frac{f_{\mathrm{Ca}}}{K_{\mathrm{Ca,Mg}}\,\mathrm{Ca}}\right) = 0

.. math::
   :label: eq-gt-na

   f_{\mathrm{Na}} - \mathrm{Na}\left(\frac{f_{\mathrm{Ca}}}{K_{\mathrm{Ca,Na}}\,\mathrm{Ca}}\right)^{1/2} = 0

.. math::
   :label: eq-gt-k

   f_{\mathrm{K}} - \mathrm{K}\left(\frac{f_{\mathrm{Ca}}}{K_{\mathrm{Ca,K}}\,\mathrm{Ca}}\right)^{1/2} = 0

.. math::
   :label: eq-gt-h

   f_H - H\left(\frac{f_{\mathrm{Ca}}}{K_{\mathrm{Ca,H}}\,\mathrm{Ca}}\right)^{1/2} = 0

.. math::
   :label: eq-cec-sum

   1 - (f_{\mathrm{Ca}} + f_{\mathrm{Al}} + f_{\mathrm{Mg}} + f_{\mathrm{Na}} + f_{\mathrm{K}} + f_H) = 0.

2. Change of variable
---------------------

Notice that every Gaines–Thomas relation :eq:`eq-gt-al`–:eq:`eq-gt-h` depends
on calcium only through the single positive ratio
:math:`f_{\mathrm{Ca}} / \mathrm{Ca}`. Introduce the auxiliary variable

.. math::
   :label: eq-def-r

   r \equiv \sqrt{\frac{f_{\mathrm{Ca}}}{\mathrm{Ca}}} > 0
   \qquad \Longleftrightarrow \qquad
   f_{\mathrm{Ca}} = r^2\,\mathrm{Ca}.

Substituting :eq:`eq-def-r` into :eq:`eq-gt-al`–:eq:`eq-gt-h` makes every
exchanged fraction linear in its own aqueous concentration, multiplied by
:math:`r` raised to the ion valence:

.. math::

   \begin{aligned}
      f_{\mathrm{Ca}} &= r^2\,\mathrm{Ca}, &
      f_{\mathrm{Mg}} &= \frac{r^2}{K_{\mathrm{Ca,Mg}}}\,\mathrm{Mg}, &
      f_{\mathrm{Na}} &= \frac{r}{\sqrt{K_{\mathrm{Ca,Na}}}}\,\mathrm{Na}, \\
      f_{\mathrm{K}}  &= \frac{r}{\sqrt{K_{\mathrm{Ca,K}}}}\,\mathrm{K}, &
      f_H             &= \frac{r}{\sqrt{K_{\mathrm{Ca,H}}}}\,H, &
      f_{\mathrm{Al}} &= \frac{r^3}{\mathrm{conv}_{\mathrm{Al}}\sqrt{K_{\mathrm{Ca,Al}}}}\,\mathrm{Al}.
   \end{aligned}

3. Exact elimination of 14 unknowns
-----------------------------------

Given any pair :math:`(H, r) \in (0, \infty)^2`, 14 of the 16 equations can
be solved explicitly in closed form.

3.1 Carbonate system (explicit in :math:`H`)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Equation :eq:`eq-ic-bal` is linear in :math:`\mathrm{CO}_{2,w}`, yielding

.. math::
   :label: eq-co2w

   \mathrm{CO}_{2,w}(H)
   = \frac{\mathrm{IC}_{\mathrm{tot}}}
          {M\left[s\left(1 + \dfrac{k_1}{H} + \dfrac{k_1 k_2}{H^2}\right)
                  + \dfrac{1 - s}{k_H}\right]}.

Substituting :eq:`eq-co2w` into :eq:`eq-alk-def` gives aqueous alkalinity as
an explicit function of :math:`H` alone:

.. math::
   :label: eq-alk-h

   \mathrm{Alk}(H)
   = \mathrm{CO}_{2,w}(H)\left(\frac{k_1}{H} + \frac{2 k_1 k_2}{H^2}\right)
     - H + \frac{k_w}{H}.

3.2 Base cations and exchanger alkalinity (explicit in :math:`r`)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Substituting the linear exchange relations from Section 2 into the mass
balances :eq:`eq-ca-bal`, :eq:`eq-mg-bal`, :eq:`eq-na-bal`, and
:eq:`eq-k-bal` yields linear equations for each aqueous concentration:

.. math::
   :label: eq-base-cations

   \begin{aligned}
      \mathrm{Ca}(r) &= \frac{\mathrm{Ca}_{\mathrm{tot}}}{N + \tfrac{1}{2}\,\mathrm{CEC}_{\mathrm{tot}}\,r^2},
      & f_{\mathrm{Ca}}(r) &= r^2\,\mathrm{Ca}(r), \\[4pt]
      \mathrm{Mg}(r) &= \frac{\mathrm{Mg}_{\mathrm{tot}}}{N + \dfrac{\mathrm{CEC}_{\mathrm{tot}}}{2 K_{\mathrm{Ca,Mg}}}\,r^2},
      & f_{\mathrm{Mg}}(r) &= \frac{r^2}{K_{\mathrm{Ca,Mg}}}\,\mathrm{Mg}(r), \\[4pt]
      \mathrm{Na}(r) &= \frac{\mathrm{Na}_{\mathrm{tot}}}{N + \dfrac{\mathrm{CEC}_{\mathrm{tot}}}{\sqrt{K_{\mathrm{Ca,Na}}}}\,r},
      & f_{\mathrm{Na}}(r) &= \frac{r}{\sqrt{K_{\mathrm{Ca,Na}}}}\,\mathrm{Na}(r), \\[4pt]
      \mathrm{K}(r)  &= \frac{\mathrm{K}_{\mathrm{tot}}}{N + \dfrac{\mathrm{CEC}_{\mathrm{tot}}}{\sqrt{K_{\mathrm{Ca,K}}}}\,r},
      & f_{\mathrm{K}}(r)  &= \frac{r}{\sqrt{K_{\mathrm{Ca,K}}}}\,\mathrm{K}(r).
   \end{aligned}

Equation :eq:`eq-ralk-def` then gives exchanger alkalinity as an explicit
function of :math:`r` alone:

.. math::
   :label: eq-ralk-r

   R_{\mathrm{alk}}(r)
   = \big(f_{\mathrm{Ca}}(r) + f_{\mathrm{Mg}}(r) + f_{\mathrm{Na}}(r) + f_{\mathrm{K}}(r)\big)\,\mathrm{CEC}_{\mathrm{tot}}.

3.3 Aluminium speciation and exchange (explicit in :math:`H, r`)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

From :eq:`eq-al-spec`, define the free-:math:`\mathrm{Al}^{3+}` fraction

.. math::
   :label: eq-alpha-al

   \alpha_{\mathrm{Al}}(H)
   = \frac{H^4}{H^4 + H^3 K_1 + H^2 K_1 K_2 + H K_1 K_2 K_3 + K_1 K_2 K_3 K_4}
   \in (0, 1),

so that :math:`\mathrm{Al} = \alpha_{\mathrm{Al}}(H)\,\mathrm{Al}_w`.
Substituting :math:`\mathrm{Al}` into :eq:`eq-gt-al` gives

.. math::

   f_{\mathrm{Al}}
   = \frac{\alpha_{\mathrm{Al}}(H)\,r^3}{\mathrm{conv}_{\mathrm{Al}}\sqrt{K_{\mathrm{Ca,Al}}}}\,\mathrm{Al}_w.

Inserting this into the aluminium mass balance :eq:`eq-al-bal`, the unit
conversion factor :math:`\mathrm{conv}_{\mathrm{Al}}` cancels in the
denominator and we obtain:

.. math::
   :label: eq-al-closed

   \mathrm{Al}_w(H, r)
   = \frac{\mathrm{Al}_{\mathrm{tot}}}
          {N + \dfrac{\mathrm{CEC}_{\mathrm{tot}}\,\alpha_{\mathrm{Al}}(H)}{3\sqrt{K_{\mathrm{Ca,Al}}}}\,r^3},
   \qquad
   \mathrm{Al}(H, r) = \alpha_{\mathrm{Al}}(H)\,\mathrm{Al}_w(H, r),
   \qquad
   f_{\mathrm{Al}}(H, r) = \frac{\alpha_{\mathrm{Al}}(H)\,r^3}{\mathrm{conv}_{\mathrm{Al}}\sqrt{K_{\mathrm{Ca,Al}}}}\,\mathrm{Al}_w(H, r).

.. note::

   When :math:`\mathrm{Al}_{\mathrm{tot}} = 0` (for example on aluminium-free
   forsterite runs), :eq:`eq-al-closed` returns
   :math:`\mathrm{Al}_w = \mathrm{Al} = f_{\mathrm{Al}} = 0` identically,
   with a strictly positive denominator :math:`N > 0` and no division by zero
   or logarithm of zero.

3.4 Exchangeable protons (explicit in :math:`H, r`)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Equation :eq:`eq-gt-h` directly gives

.. math::
   :label: eq-fh-closed

   f_H(H, r) = \frac{H\,r}{\sqrt{K_{\mathrm{Ca,H}}}}.

4. The reduced 2-unknown system in log variables
------------------------------------------------

Every equation except :eq:`eq-alk-bal` and :eq:`eq-cec-sum` is now satisfied
identically by construction. To guarantee positivity and uniform conditioning
across all pH regimes, we parameterize the two remaining unknowns in log
space:

.. math::
   :label: eq-log-vars

   u_0 = \ln H, \qquad u_1 = \ln r
   \qquad \Longleftrightarrow \qquad
   H = e^{u_0} > 0, \qquad r = e^{u_1} > 0.

The alkalinity residual :eq:`eq-alk-bal` carries units of
:math:`\mathrm{mol_c\,m^{-2}}` (which can be :math:`\sim 10^7` in
:math:`\mu\mathrm{mol}` units), whereas :eq:`eq-cec-sum` is dimensionless
:math:`O(1)`. Scaling :eq:`eq-alk-bal` by

.. math::

   \mathrm{scale}_{\mathrm{Alk}} = \max\!\big(|\mathrm{Alk}_{\mathrm{tot}}|,\; \mathrm{CEC}_{\mathrm{tot}}\big)
   \qquad (\text{floored at } 1 \text{ if } \le 0)

puts both residuals on a dimensionless :math:`O(1)` scale:

.. math::
   :label: eq-reduced-system

   \begin{aligned}
      F_1(u_0, u_1) &= \frac{\big(\mathrm{Alk}_{\mathrm{tot}} - R_{\mathrm{alk}}(e^{u_1})\big)
                             - N\,\mathrm{Alk}(e^{u_0})}
                            {\mathrm{scale}_{\mathrm{Alk}}} = 0, \\[6pt]
      F_2(u_0, u_1) &= 1 - \Big(
         f_{\mathrm{Ca}}(e^{u_1}) + f_{\mathrm{Mg}}(e^{u_1})
         + f_{\mathrm{Na}}(e^{u_1}) + f_{\mathrm{K}}(e^{u_1})
         + f_{\mathrm{Al}}(e^{u_0}, e^{u_1}) + f_H(e^{u_0}, e^{u_1})
      \Big) = 0.
   \end{aligned}

Working in :math:`(\ln H, \ln r)` keeps :math:`H > 0` and :math:`r > 0` on
every trial iterate—so the solver cannot step into negative concentrations or
:math:`1/H` singularities—and puts both unknowns on an :math:`O(1\text{–}10)`
scale across all pH regimes, which also makes finite-difference steps relative
in :math:`H` and :math:`r`.

For any fixed :math:`H > 0`, every exchange fraction increases with :math:`r`
(and :math:`f_H \to \infty`), so :math:`\sum f_i = 1` uniquely determines
:math:`r(H)`. Along that curve, increasing :math:`H` lowers both
:math:`\mathrm{Alk}(H)` and :math:`R_{\mathrm{alk}}` (as :math:`f_H` and
:math:`f_{\mathrm{Al}}` displace base cations), so :math:`F_1` increases
strictly from :math:`-\infty` to :math:`+\infty` and has a unique physical
root (:math:`H > 0`, non-negative concentrations and exchange fractions, and
:math:`\mathrm{Alk} \in \mathbb{R}`).

5. Implementation in SMEW and extensibility
-------------------------------------------

The reduction is implemented with the exact same 25-parameter signature as
the full 16-equation system:

* :func:`smew.equations.biogeochem_reduced_to_full` implements
  :eq:`eq-co2w`–:eq:`eq-fh-closed` once (compiled to a ``nogil`` C struct
  return in ``equations.pxd``).
* :func:`smew.equations.biogeochem_reduced_residual` evaluates
  :eq:`eq-reduced-system` by calling ``biogeochem_reduced_to_full``; this is
  the C callback invoked by cminpack's ``hybrd`` for
  ``BIOGEOCHEM_REDUCED_SYSTEM``.
* ``smew.biogeochem._solve_biogeochem`` adapts between the 16-variable state
  buffer and the 2-unknown solver (active by default via
  ``use_reduced_solver=True``; pass ``use_reduced_solver=False`` to run the
  legacy 16-unknown ``BIOGEOCHEM_SYSTEM``).

.. note::

   The original 16-equation formulation (:func:`smew.equations.biogeochem_residual`)
   and the general cminpack solver are retained alongside the reduced system in
   case future model extensions require them.
