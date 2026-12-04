``red_parms.nml``
=================

This file contains a single namelist called :nml:lst:`RED_PARMS` that sets
parameters relevant to the Robust Ecosystem Demography submodel
`(RED version 1.0) <https://gmd.copernicus.org/articles/13/4067/2020/>`_.
Activate RED in the :nml:mem:`JULES_VEGETATION::l_red`.

Net land-use change
-------------------

With :nml:mem:`JULES_VEGETATION::l_landuse`, RED applies net land-use change
each dynamics timestep. Expansion uses bare soil before clearing natural
vegetation; crop/pasture conversion clears the shrinking managed type.
Abandonment leaves vegetation to compete naturally. Managed cover is not
capped at prescribed fractions.

Crop top-up and pasture expansion sow only the C3 or C4 type whose natural
grass has greater carbon density per unit of its own canopy area (C3 on ties
or if neither grass is present). Existing vegetation and seeds are retained.
Sown carbon is an external input; cleared above-ground carbon enters wood
products and roots enter litter.

``RED_PARMS`` namelist members
------------------------------

.. nml:namelist:: RED_PARMS

This namelist is used to read PFT parameters that are only needed by the Robust
Ecosystem Demography (RED). Values are not used if RED is not selected.

Allometric quantities follow ``x(m) = x_ref * (m / mass_ref)**phi_x``.
The reference mass is independent of the seed mass. Mass classes are
spaced geometrically in two segments: :nml:mem:`mclass_below_small` classes
from ``mass_seed`` up to ``mass_small``, then the remaining classes from
``mass_small`` to ``mass_max``. By default ``mass_small = mass_seed`` and
``mclass_below_small = 0``, giving a single geometric series from
``mass_seed`` to ``mass_max``; a PFT with one class uses ``mass_seed`` only.
Below ``mass_small`` the leaf, fine-root and woody fractions of plant mass
are held at their values at ``mass_small``; height, crown area, balanced LAI
and growth scaling keep their power laws. Initialisation rejects negative
woody carbon at any active mass class after subtracting leaf and fine-root
carbon from total plant mass.

Existing inputs must rename ``mass0`` to ``mass_ref``, ``massi`` to
``mass_max``, ``crwn_area0`` to ``crwn_area_ref``, ``height0`` to
``height_ref``, and ``lai_bal0`` to ``lai_bal_ref``. Set the new
``mass_seed`` to the previous ``mass0`` value to preserve the original
mass grid and allometry. Replace ``tau_seed_h`` with ``tau_seed_l``.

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


.. nml:member:: mass_small

   :type: real(npft)
   :default: :nml:mem:`mass_seed`

   PFT seedling mass class (kg C) at which normal geometric spacing between
   mass classes, and the physical scaling and allometric laws for the
   leaf, fine-root and woody partition, apply. Classes between
   :nml:mem:`mass_seed` and ``mass_small`` hold the leaf, fine-root and
   woody fractions of plant mass at their ``mass_small`` values, so leaf
   carbon there is not exactly consistent with ``lma`` and balanced LAI.
   Must satisfy ``mass_seed < mass_small <= mass_ref`` (and
   ``mass_small <= mass_max``) when :nml:mem:`mclass_below_small` is
   positive, and equal :nml:mem:`mass_seed` when it is zero.


.. nml:member:: mass_max

   :type: real(npft)
   :default: None

   The highest PFT mass class (kg C). Must be at least :nml:mem:`mass_small`.


.. nml:member:: mclass

   :type: integer(npft)
   :default: None

   Number of mass classes for each PFT.


.. nml:member:: mclass_below_small

   :type: integer(npft)
   :default: 0

   Number of PFT mass classes between the seed mass (:nml:mem:`mass_seed`)
   and the small mass (:nml:mem:`mass_small`), counting ``mass_seed`` and
   excluding ``mass_small``. Seeds can be many orders of magnitude lighter
   than established plants (grams versus kilograms), so mass classes are
   distributed geometrically, and separately, below and above
   ``mass_small``. This avoids over-representing very small trees.
   The remaining ``mclass - mclass_below_small`` classes run from
   ``mass_small`` to :nml:mem:`mass_max`. Must satisfy
   ``0 <= mclass_below_small <= mclass - 1`` (so it cannot exceed
   :nml:mem:`mclass` or :nml:mem:`nmasst`). A warning is raised if it
   exceeds ``mclass - mclass_below_small``: relative growth scales as
   ``mass**(phi_g - 1)``, so it is largest in the smallest classes.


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


.. nml:member:: tau_seed_l

   :type: real(npft)
   :default: 0.67

   Mean longevity (360 days) of seeds in the RED seed pool. Must not be
   negative.


.. nml:member:: f_rs

   :type: real(npft)
   :default: 0.35

   Fraction of seeds that survive to germinate in the absence of competition
   from established plants (Moore et al., 2023). Must be in the range (0, 1].

   The baseline seed mortality rate is diagnosed under equilibrium
   assumptions as

   .. math::

      m_{seed,base} = \frac{1 - f_{rs}}{f_{rs}} \, \frac{1}{\tau_{seed,g} + \tau_{seed,l}}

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
