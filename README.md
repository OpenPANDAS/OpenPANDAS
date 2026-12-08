 Background of PANDAS

PANDAS was founded shortly after we started computational investigations in the early 1990s for porous-media models. This has been done on the basis of the FE method that had basically not been designed for porous media at that time. When Peter Ellsiepen joined my group in 1994, he suggested setting up a new FE tool from scratch that we called PANDAS (Porous media Adaptive Nonlinear finite element solver based on Differential Algebraic Systems).

Since then, we have enhanced PANDAS into a comprehensive tool capable of solving a variety of problems involving biphasic and triphasic media (solids, liquids, and gases). The package offered herewith includes the core solver with two models: a biphasic solid-and-pore-liquid problem for solving consolidation and consolidation-like phenomena, and an extension of the latter enhanced by the phase-field method for solving hydraulic fracturing scenarios. Further applications can be added by users or requested from the editor.

Wolfgang Ehlers

Contents

This repository contains the source code of the FE solver PANDAS, which is structured as follows:
´´
OpenPANDAS/
└── src/
    ├── app/
    │   └── apps/
    │       ├── 2d_fracprop/
    │       └── 3d_consolidation/
    ├── bin/
    ├── bin32/
    ├── bin64/
    ├── extern/
    ├── lib/
    ├── mak/
    ├── netlibs/
    ├── netlibs32/
    ├── netlibs64/
    ├── obj/
    ├── phy2/
    ├── phy3/
    └── tools/
 ´´   

As is shown in the directory structure, the code is organised in a modular way, separating the solver functionalities in lib, the (porous-media) physics implementations in phy2 and phy3 (2D and 3D, respectively), and the specific applications in app/apps/.

The general philosophy is to provide a modular and extendable tool as the basis for theoretical porous-media models. This is additionally reflected in the independent implementation of weak formulations and material operators, such as strain computations and many others.

In terms of continuum mechanics, OpenPANDAS provides an intuitive way to implement continuum physics based on tensor notation. Furthermore, OpenPANDAS is accompanied by an large library of mathematical operations, ranging from vector algebra to solving polynomials.

Different time-integration methods were implemented throughout the development of PANDAS to address specific research questions. Linear solvers, such as those provided by the open-source SPARSEKIT2 package (Saad (1994)) can almost be used to their full extent. The mathematical background behind PANDAS is documented by Ellsiepen (1999) or Ehlers et al. (2001).

To explore OpenPANDAS, the authors have included two ready-to-compile applications: a three-dimensional consolidation problem and a two-dimensional hydraulic fracture scenario. These examples are based on previous research publications by Ehlers & Wagner (2019) and Ehlers & Luo (2017).

A comprehensive manual, including a quick-start guide, is provided in German that can easily be translated into other languages.

The development of PANDAS up to its current state can be traced through the publications listed on the Institute of Applied Mechanics website .

In conclusion, the authors would like to explicitly thank all past and present developers and users of the code. An extended list of contributors is included in the repository.
