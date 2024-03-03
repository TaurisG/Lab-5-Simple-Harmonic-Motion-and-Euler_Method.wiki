# Goal
The goal of this lab is to collect and plot data for the position of an oscillating mass on a string as a function of time. In the second part of the lab, we will use the Euler Method to model simple harmonic motion.

# Overview
Using the general solution $x(t) = Acos(\omega t - \phi)$, we will determine the position of an oscillating mass on a string and define each of the variables used in the equation($A,\omega,\phi$). Once we have the data recorded and plotted, we will use Euler's method to calculate the position as a function of time.


## Part 1
### Collecting Data
To collect our data we set up the weighted stand on the table and hooked the spring on the hanging rod, connecting the 100g weight on the bottom of the spring.
Once the GoDirect Motion observer is connected to the laptop via Bluetooth, we place it directly below the weight.
When everything is set up, we lift the weight above its equilibrium position and drop it. The observer should calculate the data on its own.

### Uploading Data
Using the built-in snippets, we can find the code to upload our data from our computer:
```python
from google.colab import files

uploaded = files.upload()

for fn in uploaded.keys():
  print('User uploaded file "{name}" with length {length} bytes'.format(
      name=fn, length=len(uploaded[fn])))
```

Below is the code for reading in our data file from before, categorizing all of the data for us to use.
```python
from astropy.table import Table
data = Table.read("csv-export.csv")
```

The code below is used to save our time and position data for later. We also subtract the average position from the original position data. 
```python
time = data['Data Set 3:Time(s)']
position = data['Data Set 3:Position(m)']

meanpos = np.mean(position)
newpos = position - meanpos
```

### Visualizing and Analyzing the Data
Here we have the code for the plot:
```python
plt.figure(figsize=(8,6))
plt.plot(time,position,'k-',markersize=3,label='Position v Time')
plt.title('Position v Time')
plt.xlabel('Time (s)')
plt.ylabel('Position (m)')
plt.legend()
```

We also need to find the parameters for the analytic solution, where A is the amplitude, T is the period, and omega is $\omega$:
```python
A = 0.59 
T = 1.25 
omega = (2*np.pi)/(T)
```

Next, we need to create a function to calculate the position of our simple harmonic oscillator;
```python
def SHOposition(A,omega,phi,time):
  pos = np.zeros(len(time))
  for i in range(len(time)):
    pos[i] = A*np.cos((omega*time[i])-phi)
  return pos
```

and run it:
```python
phi = -.3
SHO = SHOposition(A,omega,phi,time)
```
We can determine what $\phi$ is through trial and error.

Once we have our data ready, we can plot everything
```python
plt.figure(figsize=(8,6))
plt.plot(time,newpos,'ko',markersize=3,label='Position v Time')
plt.plot(time,SHO,'b-',markersize=3,label='SHO Position')
plt.title('Position v Time')
plt.xlabel('Time (s)')
plt.ylabel('Position (m)')
plt.legend()
```

Finally, we calculate the spring constant and the initial conditions from the data.
```python
m = .1
k = (omega**2)*m
x0 = newpos[0]
a = data['Data Set 3:Velocity(m/s)']
v0 = a[0]
```

## Part 2
### Necessary Functions
To properly model our position function, we'll need a handful of functions to get our data situated. We'll need the acceleration function:
```python
def acceleration(k,m,dx):
  a = (-k*dx)/(m)
  return a
```

The analytic solution from Part 1:
```python
# overplot your analytic solution from Part 1

def SHOposition(A,omega,phi,time):
  pos = np.zeros(len(time))
  for i in range(len(time)):
    pos[i] = A*np.cos((omega*time[i])-phi)
  return pos
```

Our Initialize function:
```python
def initialize(x0,v0,tmax,dt):
  nsteps = int(tmax/dt)
  t = np.zeros(nsteps)
  pos = np.zeros(nsteps)
  pos[0] = x0
  vel = np.zeros(nsteps)
  vel[0] = v0
  return t,pos,vel
```

and our Calculate function:
```python
def calculate(t,pos,vel,k,m,dt):
  for i in range(1,len(pos)):
    pos[i] = pos[i-1] + vel[i-1]*dt
    vel[i] = vel[i-1] + acceleration(k,m,pos[i-1])*dt
    t[i] = t[i-1] + dt
  return t,pos,vel
```

Once we have all of our functions complete, we can write out the main program using the constants from Part 1:
```python
x0 = 0.5876
vx0 = -1.323
A = 0.59
m = .1
k = 2.52662
T = 1.25
omega = (2*np.pi)/(T)
phi = -.3

dt = T/100
tmax = T*5

t,pos,vel = initialize(x0,vx0,tmax,dt)
t,pos,vel = calculate(t,pos,vel,k,m,dt)

plt.figure(figsize=(8,6))
plt.plot(t,pos,'r-',markersize=3,label='Pos v Time')
plt.title('Position vs Time')
plt.ylabel('Position (m)')
plt.xlabel('Time (s)')
plt.legend()

SHO = SHOposition(A,omega,phi,t)
plt.plot(t,SHO,'b-',markersize=3,label='SHO Position')
```

### Conservation of Energy
To calculate the amount of energy in a mechanical system  we use the equation $E = KE + PE$, also written as $E = \frac{1}{2}m{v_x}^2 + \frac{1}{2}kx^2$:
```python
En = ((1/2)*m*(vel**2)) + ((1/2)*k*(pos**2))
```

We can use the equation to plot the change of energy in the system over time:
```python
plt.figure()
plt.plot(t,En,'go',markersize=3,label='Energy v Time')
plt.title('Energy vs Time')
plt.xlabel('Time (s)')
plt.ylabel('Energy (J)')
plt.legend()
```

Given the data, it seems like our Euler solution doesn't conserve energy as the total energy in the system seems to increase over time. Thus, the Euler method may not be the best approach to modeling oscillatory motion as the energy in the system should be constant, becoming either kinetic or potential energy at different points in time. 

### Euler-Cromer Solution
Here we'll adjust the calculate function to use Euler-Cromer instead of the original Euler method to determine which is better for modeling simple harmonic oscillators.
```python
def euler_cromer_calculate(t,pos,vel,k,m,dt):
  for i in range(1,len(pos)):
    vel[i] = vel[i-1] + acceleration(k,m,pos[i-1])*dt
    pos[i] = pos[i-1] + vel[i]*dt
    t[i] = t[i-1] + dt
  return t,pos,vel
```

We'll plot a new energy v time and position v time graph using the new calculate function:
```python
En = ((1/2)*m*(vel**2)) + ((1/2)*k*(pos**2))

plt.figure()
plt.plot(t,En,'go',markersize=3,label='Energy v Time')
plt.title('Energy and Position vs Time')
plt.ylabel('Energy (J) / Position (m)')
plt.xlabel('Time (s)')
plt.legend()

plt.plot(t,pos,'k-',markersize=3,label='Pos v Time')
plt.xlabel('Time (s)')
plt.legend()
```

A slight change in how the position and velocity are calculated is all that's changed between Euler and Euler-Cromer. Despite such a small change, the energy is properly conserved in the model, making it a much better method for modeling oscillatory motion.