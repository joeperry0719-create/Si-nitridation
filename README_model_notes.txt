Powder-bed heating curve model based on digitized conversion curves from the supplied IJAERS 2018 paper.

Model settings used in this run:
- Initial Si mass basis: 10.00 g
- Effective heat capacity C_eff: 300.0 J/K
- Effective heat transfer UA: 2.00 W/K
- Initial temperature: 25.0 C
- Furnace program: 10 C/min to 1000 C, then 5 C/min to target, then isothermal hold.
- Conversion during first measured interval was linearly/smoothly inferred from X(0)=0 to the first digitized point.
- N2 heat release uses 3Si+2N2->Si3N4 with |dH| = 828.9 kJ/mol Si3N4.
- NH3 heat release uses 3Si+4NH3->Si3N4+6H2 with |dH| = 828.9 - 4*46.11 = 644.46 kJ/mol Si3N4.

Important limitations:
- These are estimated curves, not measured powder-bed temperatures.
- The paper does not report Si charge mass, bed geometry, crucible mass, measured bed temperature, or UA. Therefore absolute temperature rise is model-dependent.
- For a first-order rescaling, exothermic temperature rise approximately scales with (Si mass)/(UA). If the real Si charge is 5 times larger with the same UA, the overshoot will be roughly 5 times larger.
- Gas sensible heat, radiation details, cp(T), reaction during ramp before target, and local thermal runaway inside agglomerates are not explicitly modeled.
