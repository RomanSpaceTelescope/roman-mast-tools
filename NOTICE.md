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

Adapted code (redistributed in modified form):

  roman_moransi.py is a port of the sliding Global Moran's I source mask
  in moransi_sourcemasking by H. C. Ferguson
  (https://github.com/hcferguson/moransi_sourcemasking), distributed
  under the following license:

    Copyright (C) 2010 Association of Universities for Research in Astronomy (AURA)

    Redistribution and use in source and binary forms, with or without
    modification, are permitted provided that the following conditions are met:

        1. Redistributions of source code must retain the above copyright
          notice, this list of conditions and the following disclaimer.

        2. Redistributions in binary form must reproduce the above
          copyright notice, this list of conditions and the following
          disclaimer in the documentation and/or other materials provided
          with the distribution.

        3. The name of AURA and its representatives may not be used to
          endorse or promote products derived from this software without
          specific prior written permission.

    THIS SOFTWARE IS PROVIDED BY AURA ``AS IS'' AND ANY EXPRESS OR IMPLIED
    WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF
    MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
    DISCLAIMED. IN NO EVENT SHALL AURA BE LIABLE FOR ANY DIRECT, INDIRECT,
    INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
    BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS
    OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
    ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR
    TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE
    USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH
    DAMAGE.

--------------------------------------------------------------------------
Acknowledgment of AI-Assisted Development
--------------------------------------------------------------------------

Portions of this software, including code scaffolding, documentation,
and README content, were developed with the assistance of Anthropic's
Claude large language model. All AI-generated content was reviewed,
edited, and tested by the human author(s) prior to release. The human