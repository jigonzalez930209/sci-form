# Third-party notices

sci-form's own code is MIT-licensed (see `LICENSE`). This file lists
third-party material that sci-form redistributes or converts.

## ANI-2x trained weights (TorchANI)

sci-form evaluates the trained **ANI-2x** neural-network potential:

> C. Devereux, J. S. Smith, K. K. Huddleston, K. Barros, R. Zubatyuk,
> O. Isayev, A. E. Roitberg, "Extending the Applicability of the ANI Deep
> Learning Molecular Potential to Sulfur and Halogens", *J. Chem. Theory
> Comput.* **2020**, 16, 4192–4202. doi:10.1021/acs.jctc.0c00121

The weights are not bundled with any sci-form package. The files
`ani2x-8x.safetensors` and `ani2x-member0.safetensors`, published on the
sci-form GitHub release `ani2x-weights-1`, are a format conversion
(`scripts/ani/convert_ani2x.py`, float32 values copied bit-for-bit) of the
NeuroChem files in `aiqm/ani-model-zoo`, `resources/ani-2x_8x`, commit
`3a3368bb1b6d3ae707235f7f1dedcbb7b8b8cbc2`, distributed under the MIT licence
below. sci-form's implementation of the ANI equations follows TorchANI
(also MIT, below) and matches its `ANI2x()` model numerically.

Please cite the ANI-2x paper above, and also:

- J. S. Smith, O. Isayev, A. E. Roitberg, *Chem. Sci.* **2017**, 8, 3192–3203
  (ANI-1). doi:10.1039/C6SC05720A
- X. Gao, F. Ramezanghorbani, O. Isayev, J. S. Smith, A. E. Roitberg,
  *J. Chem. Inf. Model.* **2020**, 60, 3408–3415 (TorchANI).
  doi:10.1021/acs.jcim.0c00451

### aiqm/ani-model-zoo — MIT licence

```
MIT License

Copyright (c) 2020 AIQM

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

### aiqm/torchani — MIT licence

```
Copyright 2018- Xiang Gao and other ANI developers

Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files (the "Software"), to deal in the Software without restriction, including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
```
