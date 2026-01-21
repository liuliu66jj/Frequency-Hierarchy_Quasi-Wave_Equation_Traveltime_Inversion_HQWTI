This software package provides a MATLAB implementation of a ***frequency-hierarchy quasi-wave equation traveltime inversion (HQWTI)*** framework for seismic velocity model inversion.



**Code Architecture and Workflow:**

Initial Model Construction: The script model.m generates the initial velocity model by invoking a traveltime back-projection algorithm implemented in Back\_Projection.m.

Core Inversion Procedure: The main workflow is executed by QWTI\_Inversion.m. It orchestrates the iterative inversion process, which depends on two core computational kernels:

	FDM\_2D\_Acous\_TT\_bs.m: A finite-difference method (FDM) solver for 2D acoustic wavefield forward modeling.

	FDM\_2D\_Acous\_grad\_wp.m: A function that computes the gradient of the objective function with respect to the velocity model.



**Dependencies and Input Data:**

The primary input required by this inversion code is the **traveltime dataset**. A compatible dataset from a high-frequency crosshole seismic experiment is available separately and must be cited as: High-frequency Crosshole Seismic Data (DOI: 10.5281/zenodo.18298477).



Performance Note:

Computational efficiency is optimized through parallelization. The parfor loop within the forward modeling component allows for parallel processing of individual seismic shots. Users can configure or disable this feature based on their local hardware resources.



Related paper: ***Field Evidence of Frequency-dependent Apparent Body-wave Velocity Transition*** (https://essopenarchive.org/users/1018653/articles/1378801-field-evidence-of-frequency-dependent-apparent-body-wave-velocity-transition，DOI: 10.22541/essoar.176858825.55176064/v1)

