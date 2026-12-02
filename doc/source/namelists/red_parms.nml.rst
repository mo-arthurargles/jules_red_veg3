``red_parms.nml``
=================

This file contains a single namelist called :nml:lst:`RED_PARMS` that sets
parameters relevant to the Robust Ecosystem Demography submodel
`(RED version 1.0) <https://gmd.copernicus.org/articles/13/4067/2020/>`_.
Activate RED in the :nml:mem:`JULES_VEGETATION::l_red`.

``RED_PARMS`` namelist members
------------------------------

.. nml:namelist:: RED_PARMS

This namelist is used to read PFT parameters that are only needed by the Robust
Ecosystem Demography (RED). Values are not used if RED is not selected.

Allometric quantities follow ``x(m) = x_ref * (m / mass_ref)**phi_x``.
The reference mass is independent of the seed mass. Mass classes are
geometrically spaced from ``mass_seed`` to ``mass_max``; a PFT with one
class uses ``mass_seed`` only. Initialisation rejects negative woody carbon
at any active mass class, including ``mass_seed``, after subtracting leaf
and fine-root carbon from total plant mass.

Existing inputs must rename ``mass0`` to ``mass_ref``, ``massi`` to
``mass_max``, ``crwn_area0`` to ``crwn_area_ref``, ``height0`` to
``height_ref``, and ``lai_bal0`` to ``lai_bal_ref``. Set the new
``mass_seed`` to the previous ``mass0`` value to preserve the original
mass grid and allometry.

.. note:: Where a quantity is said to have units of "/360days", this means that
   it is an amount per 360 days.

.. nml:group:: Only used when :nml:mem:`JULES_VEGETATION::l_red` = TRUE

   This group contains parameters that are only used when RED is enabled in
   JULES_VEGETATION.

.. nml:member:: alpha_recrt

   :type: real(npft)
   :default: None

   The fraction of PFT carbon assimilate devoted to reproduction.


.. nml:member:: crwn_area_ref

   :type: real(npft)
   :default: None

   PFT reference crown area at :nml:mem:`mass_ref` (m\ :sup:`2`).
   Must be positive.


.. nml:member:: dom_order

   :type: integer(npft)
   :default: None

   The value that describes the competitive hierarchy of PFTs competition in
   JULES-RED, the higher the value the more dominant: 3 (trees), 2 (shrubs),
   1 (grass).


.. nml:member:: height_ref

   :type: real(npft)
   :default: None

   PFT reference height at :nml:mem:`mass_ref` (m). Must not be negative.


.. nml:member:: lai_bal_ref

   :type: real(npft)
   :default: None

   PFT reference balanced LAI at :nml:mem:`mass_ref`
   (m\ :sup:`2`/m\ :sup:`2`). Must not be negative.


.. nml:member:: mass_ref

   :type: real(npft)
   :default: None

   PFT reference individual carbon mass for allometry (kg C). Must be
   positive; need not coincide with a mass class.


.. nml:member:: mass_seed

   :type: real(npft)
   :default: None

   PFT-specific individual seed/recruit carbon mass (kg C), also the lowest
   RED/veg3 mass class. Used to convert seed number density to seed carbon
   and reproductive carbon to seed number. Must be positive.


.. nml:member:: mass_max

   :type: real(npft)
   :default: None

   The highest PFT mass class (kg C). Must be at least :nml:mem:`mass_seed`.


.. nml:member:: mclass

   :type: integer(npft)
   :default: None

   Number of mass classes for each PFT.


.. nml:member:: mort_base

   :type: real(npft)
   :default: None

   The baseline PFT mortality rate (/360 days).


.. nml:member:: phi_a

   :type: real(npft)
   :default: 0.50

   The allometric/power scaling of PFT mass to PFT crown area
   (`West, G. B., et al 2009 <https://doi.org/10.1073/pnas.0812294106>`_).


.. nml:member:: phi_g

   :type: real(npft)
   :default: 0.75

   The allometric/power scaling of PFT mass to PFT mass growth rate
   (`West, G. B., et al., 1997 <https://www.science.org/doi/10.1126/science.276.5309.122>`_).


.. nml:member:: phi_h

   :type: real(npft)
   :default: 0.25

   The allometric/power scaling of PFT mass to PFT height
   (`Niklas, K. J., et al., 2001 <https://doi.org/10.1073/pnas.041590298>`_).


.. nml:member:: phi_l

   :type: real(npft)
   :default: 0.25

   The allometric/power scaling of PFT mass to PFT leaf area index.


.. nml:member:: k_cai

   :type: real(npft)
   :default: 1.25

   Dimensionless PFT crown-overlap coefficient for RED's closed-canopy scheme.
   Controls how quickly canopy cover saturates as crown area index increases;
   larger values give greater cover for the same crown area index.
   Must be positive.


.. nml:member:: tau_seed_g

   :type: real(npft)
   :default: 0.04

   Mean germination time (360 days) of seeds in the RED seed pool when the
   PFT NPP driving vegetation dynamics is positive, before subtracting
   litterfall and reproductive allocation. Germination is also reduced by
   competition from established plants. Must be positive.


.. nml:member:: tau_seed_h

   :type: real(npft)
   :default: 0.67

   Mean hibernation time (360 days) of seeds in the RED seed pool. Must not be
   negative.


.. nml:member:: f_rs

   :type: real(npft)
   :default: 0.35

   Fraction of seeds that survive to germinate in the absence of competition
   from established plants (Moore et al., 2023). Must be in the range (0, 1].

   The baseline seed mortality rate is diagnosed under equilibrium
   assumptions as

   .. math::

      m_{seed,base} = \frac{1 - f_{rs}}{f_{rs}} \, \frac{1}{\tau_{seed,g} + \tau_{seed,h}}

   (/360 days) and is printed at initialisation as ``mort_seed_base``.


.. nml:member:: seedNumDensity_min

   :type: real(npft)
   :default: Derived

   Minimum gridbox seed number density (m\ :sup:`-2`). The seed pool is reset
   to this value only when it falls below it; this is a safeguard and is not
   diagnosed as a flux. The corresponding minimum seed carbon is
   :nml:mem:`mass_seed` multiplied by this value.

   If omitted, natural PFTs use the density that, if all seeds were
   seedlings, would cover a fraction 10\ :sup:`-6` of the gridbox. Crop,
   pasture and irrigated crop PFTs default to zero. The seedling crown area
   is evaluated at :nml:mem:`mass_seed`, not :nml:mem:`mass_ref`.


.. nml:member:: seedNumDensity_initial

   :type: real(npft)
   :default: seedNumDensity_min

   Initial gridbox seed number density (m\ :sup:`-2`), used when
   ``seedNumDensity`` is not provided in the initial conditions.
