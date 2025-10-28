# for computing distances between planets
# according to https://ssd.jpl.nasa.gov/planets/approx_pos.html
# 6/18/25 by Teresa Begley

# import sys
import math
import matplotlib.pyplot as plt # type: ignore

dim2 = True

# Dictionary of Keplerian elements for the 8 planets (and Pluto):
# a, a', e, e', I, I', L, L', long_peri, long_peri', long_node, long_node'
# Earth is really the Earth-Moon barycenter
keplerian_elements = {"Mercury": [0.38709843, 0.0, 0.20563661, 0.00002123,
                                  7.00559432, -0.00590158, 252.25166724, 149472.67486623,
                                  77.45771895, 0.15940013, 48.33961819, -0.12214182],
                      "Venus": [0.72332102, -0.00000026, 0.00676399, -0.00005107,
                                3.39777545, 0.00043494, 181.97970850, 58517.81560260,
                                131.76755713, 0.05679648, 76.67261496, -0.27274174],
                      "Earth": [1.00000018, -0.00000003, 0.01673163, -0.00003661,
                                -0.00054346, -0.01337178, 100.46691572, 35999.37306329,
                                102.93005885, 0.31795260, -5.11260389, -0.24123856],
                      "Mars": [1.52371243, 0.00000097, 0.09336511, 0.00009149, 
                               1.85181869, -0.00724757, -4.56813164, 19140.29934243,
                               -23.917447849, 0.45223625, 49.71320984, -0.26852431],
                      "Jupiter": [5.20248019, -0.00002864, 0.04853590, 0.00018026,
                                  1.29861416, -0.00322699, 34.33479152, 3034.90371757,
                                  14.27495244, 0.18199196, 100.29282654,  0.13024619],
                      "Saturn": [9.54149883, -0.00003065, 0.05550825, -0.00032044,
                                 2.49424102, 0.00451969, 50.07571329, 1222.11494724,
                                 92.86136063, 0.54179478, 113.63998702, -0.25015002],
                      "Uranus": [19.18797948, -0.00020455, 0.04685740, -0.00001550,
                                 0.77298127, -0.00180155, 314.20276625, 428.49512595,
                                 172.43404441, 0.09266985, 73.96250215, 0.05739699],
                      "Neptune": [30.06952752, 0.00006447, 0.00895439, 0.00000818,
                                  1.77005520, 0.00022400, 304.22289287, 218.46515314,
                                  46.68158724, 0.01009938, 131.78635853, -0.00606302],
                      "Pluto": [39.48686035, 0.00449751, 0.24885238, 0.00006016, 
                                17.14104260, 0.00000501, 238.96535011, 145.18042903,
                                224.09702598, -0.00968827, 110.30167986, -0.00809981]
                      }

# Constants we need to make it valid all the way up through 3000 AD
bcsf = {"Jupiter": [-0.00012452, 0.06064060, -0.35635438, 38.35125000],
        "Saturn": [0.00025899, -0.13434469, 0.87320147, 38.35125000],
        "Uranus": [0.00058331, -0.97731848, 0.17689245, 7.67025000],
        "Neptune": [-0.00041348, 0.68346318, -0.10162547, 7.67025000],
        "Pluto": [-0.01262724, 0, 0, 0]}

# orbital periods in order to get a single orbit
orbital_periods = {"Mercury": 90, "Venus": 225, "Earth": 365, "Mars": 687, "Jupiter": 4333, "Saturn": 10759, "Uranus": 30687, "Neptune": 60190, "Pluto": 90520}

# JDN section often a day or two off from expected - fix?
# Converts Gregorian calendar date (as string) to JDN (float).
def getJDN(date):
    day = int(date[0])
    month = int(date[1])
    year = int(date[2])

    # https://orbital-mechanics.space/reference/julian-date.html
    a = (month - 14)//12
    b = 1461*(year +4800+a)
    c = 367*(month - 2-12*a)
    e = (year +4900+a)//100

    T_eph = b//4+ c//12 -3*e//4+day-32075
    # print("JDN: ", T_eph)

    T = (T_eph - 2451545.0)/36525
    return T

# Converts JDN (as a float) to Gregorian calendar date (as a string).
# https://quasar.as.utexas.edu/BillInfo/JulianDatesG.html 
def JDN2greg(JDN):
    year = int((JDN*36525)//365.25+2000)
    T = JDN*36525%365.25
    month = 0
    if T <= 31:
        month = 1
        day = T
    elif T <= 31+28:
        month = 2
        day = T-31
    elif T <= 90:
        month = 3
        day = T-59
    elif T <= 120:
        month = 4
        day = T - 90
    elif T<= 151:
        month = 5
        day = T - 120
    elif T <= 181:
        month = 6
        day = T - 151
    elif T <= 212:
        month = 7
        day = T - 181
    elif T <= 243:
        month = 8
        day = T - 212
    elif T <= 273:
        month = 9
        day = T - 243
    elif T <= 304:
        month = 10
        day = T - 273
    elif T <= 334:
        month = 11
        day = T - 304
    else:
        month = 12
        day = (T - 334)

    return str(month)+"/"+str(int(day))+"/"+str(year)
    
    
# Given a planet (as a string), JDN (as a float), gets the coordinates for that planet at that time.
# Boolean dim2 toggles whether to give [x, y, 0] in the body's orbital plane (True)
# or [x, y, z] in ecliptical coordinates (J200) if dim2 == False.
def getEcl(body, T, dim2):
     # step one: calculate current semi-major axis (a), eccentricity (e), inclination (I),
    # mean longitude (L), longitude of perihelion (w_bar), longitude of ascending node (l_n)
    a = keplerian_elements[body][0]+keplerian_elements[body][1]*T
    e = keplerian_elements[body][2]+keplerian_elements[body][3]*T
    I = keplerian_elements[body][4]+keplerian_elements[body][5]*T
    L = keplerian_elements[body][6]+keplerian_elements[body][7]*T
    w_bar = keplerian_elements[body][8]+keplerian_elements[body][9]*T
    l_n = keplerian_elements[body][10] + keplerian_elements[body][11]*T

    # step two: calculate argument of perihelion (w) and mean anomaly (M)
    w = w_bar - l_n
    if body in bcsf:
        M = L - w_bar + bcsf[body][0]*math.pow(T, 2) + bcsf[body][1]*math.cos(bcsf[body][3]*T)+bcsf[body][2]*math.sin(bcsf[body][3]*T)
    else:
        M = L - w_bar

    # step three: normalize mean anomaly and obtain eccentric anomaly (E)
    # print(M)
    M = M % 360
    if M > 180:
        M = -(360-M)
    # print(M)

    # step 3.5: solve Kepler's equation with a tolerance of 10^-6
    tol = pow(10, -6)
    e_star = e*180/math.pi
    E = M+e_star*math.sin(M*math.pi/180)
    delta_E = 1

    while delta_E > tol:
        delta_M = M - (E - e_star*math.sin(E*math.pi/180))
        delta_E = delta_M/(1+e*math.cos(E*math.pi/180))
        E += delta_E

    # step four: heliocentric coords
    # print(a)
    x_prime = a*(math.cos(E*math.pi/180)-e)
    y_prime = a*(math.sqrt((1-math.pow(e, 2)))*math.sin(E*math.pi/180))

    # step five: ecliptic coordinates (cartesian)
    w = w*math.pi/180
    l_n = l_n*math.pi/180
    I = I*math.pi/180
    x_ecl = (math.cos(w)*math.cos(l_n)-math.sin(w)*math.sin(l_n)*math.cos(I))*x_prime + (-math.sin(w)*math.cos(l_n)-math.cos(w)*math.sin(l_n)*math.cos(I))*y_prime
    y_ecl = (math.cos(w)*math.sin(l_n)+math.sin(w)*math.cos(l_n)*math.cos(I))*x_prime + (-math.sin(w)*math.sin(l_n)-math.cos(w)*math.cos(l_n)*math.cos(I))*y_prime
    z_ecl = (math.sin(w)*math.sin(I)*x_prime + math.cos(w)*math.sin(I)*y_prime)

    # return [x_ecl, y_ecl, z_ecl]
    if dim2:
        return [x_prime, y_prime, 0]
    else:
        return [x_ecl, y_ecl, z_ecl]

# Distance between two xyz coordinates.
def getDistance(pos1, pos2):
    return math.sqrt(math.pow(pos1[0]-pos2[0], 2)+math.pow(pos1[1]-pos2[1], 2)+math.pow(pos1[2]-pos2[1], 2))

# Converts astronomical units to kilometers.
def au2km(num):
    return num*1.495979e+8

def getOrbit(planet, start_date, dim2):
    T = getJDN(start_date.split("/"))
    orbit = [[], [], []]
    count = 0
    while count < orbital_periods[planet]:
        pos = getEcl(planet, T, dim2)
        orbit[0].append(pos[0])
        orbit[1].append(pos[1])
        orbit[2].append(pos[2])
        T += 1/36525
        count += 1
    return orbit


# Simulates the motion of a list of planets from start_date to end_date in 3d. Simulation step is dt in Earth days.
def sim3d(planet_list, start_date, end_date, dt):
    T  = getJDN(start_date.split("/"))
    T2 = getJDN(end_date.split("/"))

    orbit_color = plt.get_cmap("Dark2")
    planet_color = plt.get_cmap("Dark2")
    plt.ion()
    plt.axes(projection = "3d")
    # ax.set_xlim(-5, 5)
    # ax.set_ylim(-5, 5)
    # ax.set_zlim(-0.1, 0.1)

    planet_orbits = []
    # initialize list of previous planet positions
    count = 0
    for planet in planet_list:
        count +=1
        orbit = getOrbit(planet, start_date, False)
        planet_orbits.append(orbit)

    while T < T2:

        ax = plt.gca()
        ax.clear()
        
        planet_num = 0
        plt.title(JDN2greg(T))
        plt.plot(0,0,'o', color = (0, 0, 0))

        for planet in planet_list:
            d = getEcl(planet, T, False)
            plt.plot(planet_orbits[planet_num][0], planet_orbits[planet_num][1], planet_orbits[planet_num][2], color = orbit_color(planet_num))
            plt.plot(d[0], d[1], d[2], 'o', color = planet_color(planet_num))
            planet_num += 1

        T += dt/36525
        plt.pause(0.0001)

# Simulates the motion of a list of planets from start_date to end_date in 2d. Simulation step is dt in Earth days.
def sim2d(planet_list, start_date, end_date, dt):
    T = getJDN(start_date.split("/"))
    T2 = getJDN(end_date.split("/"))

    orbit_color = plt.get_cmap("Dark2")
    planet_color = plt.get_cmap("Dark2")
    plt.ion()
    # plt.xlim(-5, 5)
    # plt.ylim(-5, 5)

    planet_orbits = []
    # initialize list of previous planet positions
    count = 0
    for planet in planet_list:
        count +=1
        orbit = getOrbit(planet, start_date, True)
        planet_orbits.append(orbit)

    while T < T2:

        ax = plt.gca()
        ax.clear()
        
        planet_num = 0
        plt.title(JDN2greg(T))
        plt.plot(0,0,'o', color = (0, 0, 0))

        for planet in planet_list:
            d = getEcl(planet, T, True)
            plt.plot(planet_orbits[planet_num][0], planet_orbits[planet_num][1], color = orbit_color(planet_num))
            plt.plot(d[0], d[1], 'o', color = planet_color(planet_num))
            planet_num += 1

        T += dt/36525
        plt.pause(0.0001)


# Plots distance between two planets over time. If km == True, in kilometers.
# Otherwise, uses astronomical units.
# Prints the average distance at the end.
def plotDistance(planet1, planet2, start_date, end_date, dt, km):
    T1 = getJDN(start_date.split("/"))
    T2 = getJDN(end_date.split("/"))
    distance = []
    time = []
    count = 0

    while(T1 < T2):
        d1 = getEcl(planet1, T1, False)
        d2 = getEcl(planet2, T1, False)
        T1 += dt/36525
        count += dt
        time.append(count)

        if km:
            unit = " (km)"
            distance.append(au2km(getDistance(d1, d2)))
        else:
            unit = " (au)"
            distance.append(getDistance(d1, d2))
        
        # plt.figure(2)
    plt.plot(time, distance)
    plt.grid(True)
    plt.xlabel("Time ("+start_date+" to "+end_date+", in days)")
    plt.ylabel("Distance between " + planet1 + " and " + planet2 +unit)
    plt.show()
    print("Average distance:", sum(distance)/len(distance), unit)
        
try:
    #sim2d(["Mercury", "Venus","Earth", "Mars", "Jupiter", "Saturn", "Neptune", "Uranus", "Pluto"], "19/6/2025", "19/6/3000", 180)
    plotDistance("Earth", "Mars", "5/7/2000", "9/1/2002", 1, True)
    sim3d(["Earth", "Mars"], "5/7/2000", "9/1/2002", 1)

except KeyboardInterrupt:
    print("\nExiting.")