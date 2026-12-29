# About
A simple program to calculate and plot relative positions of planets according to the method in https://ssd.jpl.nasa.gov/planets/approx_pos.html. If you're trying to do this yourself, there are programs by real astrophysicists that will get you much better and more accurate results: for instance, try NASA's Horizons system. This was just a short project I made for fun on vacation. I am about 85% sure it works but have not tested it extensively.

# Sources/explanation

* https://ssd.jpl.nasa.gov/planets/approx_pos.html
* https://www.researchgate.net/publication/232203657_Orbital_Ephemerides_of_the_Sun_Moon_and_Planets


# Usage

## sim3d

* Arguments: a list of planet names as strings (plus optionally Pluto), start date (as string "M/D/YYYY"), end date (same format), time step dt
* Creates a 3d plot of the orbits of the named planets.

## sim2d

* Arguments: a list of planet names as strings, start date, end date, time step dt.
* Creates a 2d plot of the orbits of the named planets on the J2000 ecliptic plane.

## plotDistance

* Arguments: name of one planet as string, name of another planet as string, start date, end date, time step dt, boolean value deciding whether to plot in kilometers (True) or astronomical units (False).
* Plots the distance between two planets over a certain amount of time and calculates the average distance between them.