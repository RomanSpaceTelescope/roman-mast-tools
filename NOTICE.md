roman-mast-tools
Copyright 2026 United States Government as represented by the
Administrator of the National Aeronautics and Space Administration.
All Rights Reserved.

Developed at NASA Goddard Space Flight Center (GSFC).

This project is a lightweight collection of Python utilities that wrap
publicly available Roman Space Telescope data services (MAST archive,
MAST Engineering Database, and public S3 buckets under s3://stpubdata/).
It does not include or redistribute any restricted or proprietary data.

--------------------------------------------------------------------------
Third-Party Software
--------------------------------------------------------------------------

This project depends on, but does not redistribute, the following
open-source packages. Each is used under its own license; see the
respective project for details.

  numpy, scipy              (BSD-3-Clause)
  astropy, photutils        (BSD-3-Clause)
  matplotlib                (Matplotlib License, BSD-style)
  pandas, pyarrow           (BSD-3-Clause / Apache-2.0)
  roman_datamodels,
      romancal, rad, gwcs,
      asdf                  (BSD-3-Clause; Space Telescope Science
                             Institute)
  astroquery                (BSD-3-Clause)
  s3fs, fsspec, requests    (BSD-3-Clause / Apache-2.0)
  pyyaml                    (MIT)
  keyring, python-dotenv    (MIT / BSD-3-Clause)

--------------------------------------------------------------------------
Optional Dependency: CrowdPhot.jl
--------------------------------------------------------------------------

roman-phot --crowdphot runs CrowdPhot.jl
(https://github.com/crowdphot/CrowdPhot.jl), PSF photometry in crowded
stellar fields for the Roman Space Telescope, by Chris Garling and
contributors. Copyright (c) 2026 Chris Garling, MIT License; the parts of
CrowdPhot.jl derived from JuliaMath/Bessels.jl are Copyright (c) 2021-2023
Michael Helton, Oscar Smith, Chris Geoga, and contributors, MIT License.

CrowdPhot.jl is not included in or redistributed with this project. It is
installed separately, only on request (pip extra "crowd" + the
roman-crowdphot-install command, which uses juliapkg, MIT License,
https://github.com/JuliaPy/pyjuliapkg). The Julia driver scripts in
src/roman_crowdphot_jl/ are part of this project and call CrowdPhot.jl's
public functions.

--------------------------------------------------------------------------
Methods From Other Work
--------------------------------------------------------------------------

roman_clean.py uses the methods of flo by Dario Fadda
(https://github.com/darioflute/flo): replacing saturated star cores with a
scaled PSF, the guide-window offsets, and the positions of round detector
defects. flo is GPL-licensed. No flo source code or data file is included
in this project; roman_clean.py is a separate implementation.

--------------------------------------------------------------------------
Acknowledgment of AI-Assisted Development
--------------------------------------------------------------------------

Portions of this software, including code scaffolding, documentation,
and README content, were developed with the assistance of Anthropic's
Claude large language model. All AI-generated content was reviewed,
edited, and tested by the human author(s) prior to release. The human