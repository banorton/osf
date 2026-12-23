<p align="center"><img src="docs/images/logo.png" alt="Optical Simulation Framework logo" width="350"></p>

> **This project is no longer maintained.** It stays up as a record of what it could do. Issues and pull requests won't be reviewed.

OSF is a scriptable MATLAB toolbox for building and simulating Fourier-optical systems. You place sources, lenses, apertures, gratings, diffusers, filters, and detectors at set distances, then propagate a 1D or 2D field through them with the angular spectrum method.

## What it could do

### Image through a 4f system
A USAF target propagated through a 4f system, with the detector moved past the image plane to show defocus.

<img src="docs/images/usaf_defocus.png" alt="USAF target at 0 to 10 mm past the image plane, blurring with distance" width="600">

### Draw the system
A ray diagram generated automatically from the 4f system above.

<img src="docs/images/ray_diagram_4f.png" alt="Ray diagram of a 4f system with two lenses" width="600">

### Scan a field along its path
Double-slit interference. Left: row-averaged intensity over propagation distance. Right: field amplitude at the detector.

<img src="docs/images/double_slit.png" alt="Double-slit interference pattern forming over distance, and the resulting fringes" width="800">

### Build systems in a GUI
<img src="docs/images/gui.png" alt="OSF app showing a two-lens system and its settings" width="700">

## Example

With the repo root on your MATLAB path:

```matlab
import osf.*;

sim = Sim(10e-6, 5e-3);            % 10 um resolution, 5 mm field of view
sim.addSource(532e-9);             % wavelength
sim.addLens(100e-3, 100e-3);       % distance from last element, focal length
sim.addPlane(100e-3, name='Fourier Plane');
sim.addLens(100e-3, 100e-3);
sim.addDetector(100e-3, show=false);

object = sim.newField().setAmplitude(0, 'rect', [2e-3 2e-3]);
fields = sim.prop(object, collect=true);

show(fields);                      % field at each plane
show(sim);                         % system layout
```

More in [`examples/`](examples): spatial filtering, phase contrast, gratings, and scattering.
