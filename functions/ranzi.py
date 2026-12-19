"""
Functions for Ranzi 2014 kinetic reaction schemes for biomass pyrolysis. See
comments in each function for more details.

Reference:
Ranzi, Corbetta, Pierucci, 2014. Chemical Engineering Science, 110, pp 2-12.
"""

import numpy as np

# Atomic weights [g/mol] and species molecular weights for mass-basis conversion
_C, _H, _O = 12.011, 1.008, 15.999
_MW = {
    0: _C + _O,                    # CO
    1: _C + 2 * _O,                # CO2
    2: _C + 2 * _H + _O,           # CH2O
    3: _C + 2 * _H + 2 * _O,       # HCOOH
    4: _C + 4 * _H + _O,           # CH3OH
    5: _C + 4 * _H,                # CH4
    6: 2 * _C + 2 * _H + 2 * _O,   # Glyox (C2H2O2)
    7: 2 * _C + 4 * _H,            # C2H4
    8: 2 * _C + 4 * _H + _O,       # C2H4O
    9: 2 * _C + 4 * _H + 2 * _O,   # HAA (C2H4O2)
    10: 2 * _C + 6 * _H + _O,      # C2H5OH
    11: 3 * _C + 6 * _H + _O,      # C3H6O
    12: 5 * _C + 8 * _H + 4 * _O,  # Xylan (C5H8O4)
    13: 6 * _C + 6 * _H + _O,      # Phenol (C6H6O)
    14: 6 * _C + 6 * _H + 3 * _O,  # HMFU (C6H6O3)
    15: 6 * _C + 10 * _H + 5 * _O, # LVG (C6H10O5)
    16: 9 * _C + 10 * _H + 2 * _O, # Coumaryl (C9H10O2)
    17: 11 * _C + 12 * _H + 4 * _O,# FE2MACR (C11H12O4)
    18: 2 * _H,                    # H2
    19: 2 * _H + _O,               # H2O
    20: _C,                        # Char
}
_MW_LIGC = 15 * _C + 14 * _H + 4 * _O
_MW_LIGCC = 15 * _C + 14 * _H + 4 * _O
_MW_LIGH = 22 * _C + 28 * _H + 9 * _O
_MW_LIGO = 20 * _C + 22 * _H + 10 * _O
_MW_LIGOH = 19 * _C + 22 * _H + 8 * _O
_MW_LIG = 11 * _C + 12 * _H + 4 * _O


def _mass_fracs(stoich):
    """Convert molar stoichiometric coefficients {species_idx: nu} to mass fractions."""
    masses = {idx: nu * _MW[idx] for idx, nu in stoich.items()}
    total = sum(masses.values())
    return {idx: m / total for idx, m in masses.items()}


def ranzicell(rhow, wt, T, dt, nt):
    """
    Cellulose reactions CELL from Ranzi 2014 paper for biomass pyrolysis.

    Parameters
    ----------
    rhow = wood density, kg/m^3
    wt = weight percent of cellulose, %
    T = temperature, K
    dt = time step, s
    nt = total number of time steps

    Returns
    -------
    main/rhow = mass fraction of main group, (-)
    prod/rhow = mass fraction of product group, (-)
    """

    # vector for initial wood concentration, kg/m^3
    pw = np.ones(nt)*rhow

    # vectors to store main product concentrations, kg/m^3
    cell = pw*(wt/100)      # initial cellulose conc. in wood
    g1 = np.zeros(nt)       # G1
    cella = np.zeros(nt)    # CELLA
    lvg = np.zeros(nt)      # LVG
    g4 = np.zeros(nt)       # G4

    R = 1.987   # universal gas constant, kcal/kmol*K

    # reaction rate constant for each reaction, 1/s
    # A = pre-factor (1/s) and E = activation energy (kcal/kmol)
    K1 = 4e7 * np.exp(-31000 / (R * T))         # CELL -> G1
    K2 = 4e13 * np.exp(-45000 / (R * T))        # CELL -> CELLA
    K3 = 1.8 * T * np.exp(-10000 / (R * T))     # CELLA -> LVG
    K4 = 0.5e9 * np.exp(-29000 / (R * T))       # CELLA -> G4

    # mass fractions for product groups (normalized on a mass basis)
    # note: CELLA -> G4 coefficients sum to (C+0.10, H+0.40) relative to C6H10O5
    mf_g1 = _mass_fracs({19: 5, 20: 6})
    mf_g4 = _mass_fracs({
        0: 0.16, 1: 0.21, 2: 0.4, 3: 0.02, 5: 0.1, 6: 0.2, 8: 0.1,
        9: 0.8, 11: 0.3, 14: 0.25, 18: 0.1, 19: 0.83, 20: 0.61,
    })

    # calculate concentrations for main groups, kg/m^3
    for i in range(1, nt):
        r1 = K1 * cell[i-1]     # CELL -> G1
        r2 = K2 * cell[i-1]     # CELL -> CELLA
        r3 = K3 * cella[i-1]    # CELLA -> LVG
        r4 = K4 * cella[i-1]    # CELLA -> G4
        cell[i] = cell[i-1] - (r1+r2)*dt            # CELL
        g1[i] = g1[i-1] + r1*dt                     # G1
        cella[i] = cella[i-1] + r2*dt - (r3+r4)*dt  # CELLA
        lvg[i] = lvg[i-1] + r3*dt                   # LVG
        g4[i] = g4[i-1] + r4*dt                     # G4

    # store main groups in array
    main = np.array([cell, g1, cella, lvg, g4])

    # array to store product concentrations as a density, kg/m^3
    prod = np.zeros([21, nt])
    for idx, mf in mf_g1.items():
        prod[idx] += mf * g1
    for idx, mf in mf_g4.items():
        prod[idx] += mf * g4
    prod[15] += lvg                                 # LVG

    # return arrays of main groups and products as mass fraction, (-)
    return main/rhow, prod/rhow


def ranzihemi(rhow, wt, T, dt, nt):
    """
    Hemicellulose reactions HCE from Ranzi 2014 paper for biomass pyrolysis.

    Parameters
    ----------
    rhow = wood density, kg/m^3
    wt = weight percent of hemicellulose, %
    T = temperature, K
    dt = time step, s
    nt = total number of time steps

    Returns
    -------
    main/rhow = mass fraction of main group, (-)
    prod/rhow = mass fraction of product group, (-)
    """

    # vector for initial wood concentration, kg/m^3
    pw = np.ones(nt)*rhow

    # vectors to store main product concentrations, kg/m^3
    hce = pw*(wt/100)   # initial hemicellulose conc. in wood
    g1 = np.zeros(nt)   # G1
    g2 = np.zeros(nt)   # G2
    g3 = np.zeros(nt)   # G3
    g4 = np.zeros(nt)   # G4
    xyl = np.zeros(nt)  # Xylan

    R = 1.987   # universal gas constant, kcal/kmol*K

    # reaction rate constant for each reaction, 1/s
    # A = pre-factor (1/s) and E = activation energy (kcal/kmol)
    K1 = 0.33e10 * np.exp(-31000 / (R * T))     # HCE -> G1
    K2 = 0.33e10 * np.exp(-33000 / (R * T))     # HCE2 -> G2
    K3 = 0.05 * T * np.exp(-8000 / (R * T))     # HCE1 -> G3
    K4 = 1e9 * np.exp(-32000 / (R * T))         # HCE1 -> G4
    K5 = 0.9 * T * np.exp(-11000 / (R * T))     # HCE1 -> Xylan

    # mass fractions for product groups (normalized on a mass basis)
    mf_g2 = _mass_fracs({
        0: 0.175, 1: 0.675, 2: 1.425, 3: 0.025, 4: 0.3,
        5: 0.25, 7: 0.275, 9: 0.2, 10: 0.1, 19: 0.2, 20: 1.0,
    })
    mf_g3 = _mass_fracs({
        0: 0.45, 1: 0.75, 2: 1.7, 3: 0.05,
        5: 0.625, 7: 0.375, 19: 0.25, 20: 0.675,
    })
    mf_g4 = _mass_fracs({
        0: 0.5, 1: 0.775, 2: 1.2, 3: 0.025, 4: 0.55,
        5: 0.325, 7: 0.25, 10: 0.125, 18: 0.125, 19: 0.025, 20: 0.875,
    })

    # track HCE1 and HCE2 separately so reactions only consume their own pool
    hce1 = np.zeros(nt)
    hce2 = np.zeros(nt)

    # calculate concentrations for main groups, kg/m^3
    # HCE -> 0.4 HCE1 + 0.6 HCE2 (equal molar weights, mass split 0.4 / 0.6)
    for i in range(1, nt):
        r1 = K1 * hce[i-1]      # HCE -> 0.4 HCE1 + 0.6 HCE2
        r2 = K2 * hce2[i-1]     # HCE2 -> G2
        r3 = K3 * hce1[i-1]     # HCE1 -> G3
        r4 = K4 * hce1[i-1]     # HCE1 -> G4
        r5 = K5 * hce1[i-1]     # HCE1 -> Xylan
        hce[i] = hce[i-1] - r1*dt                       # HCE
        hce1[i] = hce1[i-1] + 0.4*r1*dt - (r3+r4+r5)*dt # HCE1
        hce2[i] = hce2[i-1] + 0.6*r1*dt - r2*dt         # HCE2
        g1[i] = hce1[i] + hce2[i]                       # G1 = HCE1 + HCE2
        g2[i] = g2[i-1] + r2*dt                         # G2
        g3[i] = g3[i-1] + r3*dt                         # G3
        g4[i] = g4[i-1] + r4*dt                         # G4
        xyl[i] = xyl[i-1] + r5*dt                       # Xylan

    # store main groups in array
    main = np.array([hce, g1, g2, g3, g4, xyl])

    # array to store product concentrations as a density, kg/m^3
    prod = np.zeros([21, nt])
    for idx, mf in mf_g2.items():
        prod[idx] += mf * g2
    for idx, mf in mf_g3.items():
        prod[idx] += mf * g3
    for idx, mf in mf_g4.items():
        prod[idx] += mf * g4
    prod[12] += xyl                                     # Xylan

    # return arrays of main groups and products as mass fraction, (-)
    return main/rhow, prod/rhow


def ranziligc(rhow, wt, T, dt, nt):
    """
    Lignin carbon rich reactions LIG-C from Ranzi 2014 paper for biomass pyrolysis.

    Parameters
    ----------
    rhow = wood density, kg/m^3
    wt = weight percent of lignin-c, %
    T = temperature, K
    dt = time step, s
    nt = total number of time steps

    Returns
    -------
    main/rhow = mass fraction of main group, (-)
    prod/rhow = mass fraction of product group, (-)
    """

    # vector for initial wood concentration, kg/m^3
    pw = np.ones(nt)*rhow

    # vectors to store main product concentrations, kg/m^3
    ligc = pw*(wt/100/3)    # initial lignin in wood, assume 1/3 of total lignin
    g1 = np.zeros(nt)
    g2 = np.zeros(nt)

    R = 1.987       # universal gas constant, kcal/kmol*K

    # reaction rate constant for each reaction, 1/s
    # A = pre-factor (1/s) and E = activation energy (kcal/kmol)
    K1 = 1.33e15 * np.exp(-48500 / (R * T))     # LIG-C -> G1
    K2 = 1.6e6 * np.exp(-31500 / (R * T))       # LIG-CC -> G2

    # separate reactive LIG-CC intermediate from inert G1 product accumulator
    f_ligcc = (0.35 * _MW_LIGCC) / _MW_LIGC
    mf_g1_prod = _mass_fracs({
        0: 0.32, 2: 1.0, 5: 0.495, 7: 0.41, 13: 0.08, 16: 0.1, 19: 1.0, 20: 5.735,
    })
    mf_g2 = _mass_fracs({
        0: 0.8, 2: 1.0, 5: 0.65, 7: 0.6, 9: 0.35, 13: 0.2, 16: 0.3, 19: 0.7, 20: 6.75,
    })
    ligcc = np.zeros(nt)
    g1_prod = np.zeros(nt)

    # calculate concentrations for main groups, kg/m^3
    for i in range(1, nt):
        r1 = K1 * ligc[i-1]             # LIG-C -> 0.35 LIG-CC + G1 products
        r2 = K2 * ligcc[i-1]            # LIG-CC -> G2
        ligc[i] = ligc[i-1] - r1*dt                         # LIG-C
        ligcc[i] = ligcc[i-1] + f_ligcc*r1*dt - r2*dt       # LIG-CC
        g1_prod[i] = g1_prod[i-1] + (1 - f_ligcc)*r1*dt     # inert G1 products
        g1[i] = ligcc[i] + g1_prod[i]                       # total G1
        g2[i] = g2[i-1] + r2*dt                             # G2

    # store main groups in array
    main = np.array([ligc, g1, g2])

    # array to store product concentrations as a density, kg/m^3
    prod = np.zeros([21, nt])
    for idx, mf in mf_g1_prod.items():
        prod[idx] += mf * g1_prod
    for idx, mf in mf_g2.items():
        prod[idx] += mf * g2

    # return arrays of main groups and products as mass fractions, (-)
    return main/rhow, prod/rhow


def ranziligh(rhow, wt, T, dt, nt):
    """
    Lignin hydrogen rich reactions LIG-H from Ranzi 2014 paper for biomass pyrolysis.

    Parameters
    ----------
    rhow = wood density, kg/m^3
    wt = weight percent of lignin-h, %
    T = temperature, K
    dt = time step, s
    nt = total number of time steps

    Returns
    -------
    main/rhow = mass fraction of main group, (-)
    prod/rhow = mass fraction of product group, (-)
    """

    # vector for initial wood concentration, kg/m^3
    pw = np.ones(nt)*rhow

    # vectors to store main product concentrations, kg/m^3
    ligh = pw*(wt/100/3)    # initial lignin in wood, assume 1/3 of total lignin
    g1 = np.zeros(nt)       # G1
    g2 = np.zeros(nt)       # G2
    g3 = np.zeros(nt)       # G3
    g4 = np.zeros(nt)       # G4
    g5 = np.zeros(nt)       # G5
    fe2macr = np.zeros(nt)  # FE2MACR

    R = 1.987       # universal gas constant, kcal/kmol*K

    # reaction rate constant for each reaction, 1/s
    # A = pre-factor (1/s) and E = activation energy (kcal/kmol)
    K1 = 0.67e13 * np.exp(-37500 / (R * T))     # LIG-H -> G1
    K2 = 33 * np.exp(-15000 / (R * T))          # LIG-OH -> G2
    K3 = 0.5e8 * np.exp(-30000 / (R * T))       # LIG-OH -> LIG
    K4 = 0.083 * T * np.exp(-8000 / (R * T))    # LIG -> G4
    K5 = 0.4e9 * np.exp(-30000 / (R * T))       # LIG -> G5
    K6 = 2.4 * T * np.exp(-12000 / (R * T))     # LIG -> FE2MACR

    # separate reactive LIG-OH and LIG intermediates from inert product pools
    f_ligoh = _MW_LIGOH / _MW_LIGH
    f_lig = _MW_LIG / _MW_LIGOH
    mf_g2 = _mass_fracs({
        0: 2.1, 2: 3.9, 4: 0.5, 5: 1.75, 7: 0.3, 18: 0.5, 19: 1.5, 20: 10.15,
    })
    mf_g3_prod = _mass_fracs({
        0: 1.3, 1: 0.05, 2: 0.6, 3: 0.05, 4: 1.0,
        5: 0.45, 7: 0.2, 18: 0.15, 19: 0.9, 20: 4.15,
    })
    mf_g4 = _mass_fracs({
        0: 0.6, 2: 2.4, 4: 0.4, 5: 0.6, 7: 0.5, 19: 0.6, 20: 6.0,
    })
    mf_g5 = _mass_fracs({
        0: 1.45, 2: 0.7, 3: 0.05, 4: 0.4, 5: 0.6,
        7: 0.65, 8: 0.2, 11: 0.2, 19: 0.95, 20: 5.5,
    })
    ligoh = np.zeros(nt)
    g1_prod = np.zeros(nt)
    lig = np.zeros(nt)
    g3_prod = np.zeros(nt)

    # calculate concentrations for main groups, kg/m^3
    for i in range(1, nt):
        r1 = K1 * ligh[i-1]             # LIG-H -> LIG-OH + C3H6O
        r2 = K2 * ligoh[i-1]            # LIG-OH -> G2
        r3 = K3 * ligoh[i-1]            # LIG-OH -> LIG + G3 products
        r4 = K4 * lig[i-1]              # LIG -> G4
        r5 = K5 * lig[i-1]              # LIG -> G5
        r6 = K6 * lig[i-1]              # LIG -> FE2MACR
        ligh[i] = ligh[i-1] - r1*dt                         # LIG-H
        ligoh[i] = ligoh[i-1] + f_ligoh*r1*dt - (r2+r3)*dt  # LIG-OH
        g1_prod[i] = g1_prod[i-1] + (1 - f_ligoh)*r1*dt     # C3H6O from LIG-H
        g1[i] = ligoh[i] + g1_prod[i]                       # total G1
        g2[i] = g2[i-1] + r2*dt                             # G2
        lig[i] = lig[i-1] + f_lig*r3*dt - (r4+r5+r6)*dt     # LIG
        g3_prod[i] = g3_prod[i-1] + (1 - f_lig)*r3*dt       # inert G3 products
        g3[i] = lig[i] + g3_prod[i]                         # total G3
        g4[i] = g4[i-1] + r4*dt                             # G4
        g5[i] = g5[i-1] + r5*dt                             # G5
        fe2macr[i] = fe2macr[i-1] + r6*dt                   # FE2MACR

    # store main groups in array
    main = np.array([ligh, g1, g2, g3, g4, g5, fe2macr])

    # array to store product concentrations as a density, kg/m^3
    prod = np.zeros([21, nt])
    prod[11] += g1_prod                                     # C3H6O
    for idx, mf in mf_g2.items():
        prod[idx] += mf * g2
    for idx, mf in mf_g3_prod.items():
        prod[idx] += mf * g3_prod
    for idx, mf in mf_g4.items():
        prod[idx] += mf * g4
    for idx, mf in mf_g5.items():
        prod[idx] += mf * g5
    prod[17] += fe2macr                                     # FE2MACR

    # return arrays of main groups and products as mass fractions, (-)
    return main/rhow, prod/rhow


def ranziligo(rhow, wt, T, dt, nt):
    """
    Lignin oxygen rich reactions LIG-O from Ranzi 2014 paper for biomass pyrolysis.

    Parameters
    ----------
    rhow = wood density, kg/m^3
    wt = weight percent of lignin-o, %
    T = temperature, K
    dt = time step, s
    nt = total number of time steps

    Returns
    -------
    main/rhow = mass fraction of main group, (-)
    prod/rhow = mass fraction of product group, (-)
    """

    # vector for initial wood concentration, kg/m^3
    pw = np.ones(nt)*rhow

    # vectors to store main product concentrations, kg/m^3
    ligo = pw*(wt/100/3)    # initial lignin in wood, assume 1/3 of total lignin
    g1 = np.zeros(nt)       # G1
    g2 = np.zeros(nt)       # G2
    g3 = np.zeros(nt)       # G3
    g4 = np.zeros(nt)       # G4
    g5 = np.zeros(nt)       # G5
    fe2macr = np.zeros(nt)  # FE2MACR

    R = 1.987       # universal gas constant, kcal/kmol*K

    # reaction rate constant for each reaction, 1/s
    # A = pre-factor (1/s) and E = activation energy (kcal/kmol)
    K1 = 0.33e9 * np.exp(-25500 / (R * T))      # LIG-O -> G1
    K2 = 33 * np.exp(-15000 / (R * T))          # LIG-OH -> G2
    K3 = 0.5e8 * np.exp(-30000 / (R * T))       # LIG-OH -> LIG
    K4 = 0.083 * T * np.exp(-8000 / (R * T))    # LIG -> G4
    K5 = 0.4e9 * np.exp(-30000 / (R * T))       # LIG -> G5
    K6 = 2.4 * T * np.exp(-12000 / (R * T))     # LIG -> FE2MACR

    # separate reactive LIG-OH and LIG intermediates from inert product pools
    f_ligoh = _MW_LIGOH / _MW_LIGO
    f_lig = _MW_LIG / _MW_LIGOH
    mf_g2 = _mass_fracs({
        0: 2.1, 2: 3.9, 4: 0.5, 5: 1.75, 7: 0.3, 18: 0.5, 19: 1.5, 20: 10.15,
    })
    mf_g3_prod = _mass_fracs({
        0: 1.3, 1: 0.05, 2: 0.6, 3: 0.05, 4: 1.0,
        5: 0.45, 7: 0.2, 18: 0.15, 19: 0.9, 20: 4.15,
    })
    mf_g4 = _mass_fracs({
        0: 0.6, 2: 2.4, 4: 0.4, 5: 0.6, 7: 0.5, 19: 0.6, 20: 6.0,
    })
    mf_g5 = _mass_fracs({
        0: 1.45, 2: 0.7, 3: 0.05, 4: 0.4, 5: 0.6,
        7: 0.65, 8: 0.2, 11: 0.2, 19: 0.95, 20: 5.5,
    })
    ligoh = np.zeros(nt)
    g1_prod = np.zeros(nt)
    lig = np.zeros(nt)
    g3_prod = np.zeros(nt)

    # calculate concentrations for main groups, kg/m^3
    for i in range(1, nt):
        r1 = K1 * ligo[i-1]             # LIG-O -> LIG-OH + CO2
        r2 = K2 * ligoh[i-1]            # LIG-OH -> G2
        r3 = K3 * ligoh[i-1]            # LIG-OH -> LIG + G3 products
        r4 = K4 * lig[i-1]              # LIG -> G4
        r5 = K5 * lig[i-1]              # LIG -> G5
        r6 = K6 * lig[i-1]              # LIG -> FE2MACR
        ligo[i] = ligo[i-1] - r1*dt                         # LIG-O
        ligoh[i] = ligoh[i-1] + f_ligoh*r1*dt - (r2+r3)*dt  # LIG-OH
        g1_prod[i] = g1_prod[i-1] + (1 - f_ligoh)*r1*dt     # CO2 from LIG-O
        g1[i] = ligoh[i] + g1_prod[i]                       # total G1
        g2[i] = g2[i-1] + r2*dt                             # G2
        lig[i] = lig[i-1] + f_lig*r3*dt - (r4+r5+r6)*dt     # LIG
        g3_prod[i] = g3_prod[i-1] + (1 - f_lig)*r3*dt       # inert G3 products
        g3[i] = lig[i] + g3_prod[i]                         # total G3
        g4[i] = g4[i-1] + r4*dt                             # G4
        g5[i] = g5[i-1] + r5*dt                             # G5
        fe2macr[i] = fe2macr[i-1] + r6*dt                   # FE2MACR

    # store main groups in array
    main = np.array([ligo, g1, g2, g3, g4, g5, fe2macr])

    # array to store product concentrations as a density, kg/m^3
    prod = np.zeros([21, nt])
    prod[1] += g1_prod                                      # CO2
    for idx, mf in mf_g2.items():
        prod[idx] += mf * g2
    for idx, mf in mf_g3_prod.items():
        prod[idx] += mf * g3_prod
    for idx, mf in mf_g4.items():
        prod[idx] += mf * g4
    for idx, mf in mf_g5.items():
        prod[idx] += mf * g5
    prod[17] += fe2macr                                     # FE2MACR

    # return arrays of main groups and products as mass fractions, (-)
    return main/rhow, prod/rhow
