This is an automatic translation and may be incorrect in some places. See the source README and examples for authoritative information.

[![latest](https://img.shields.io/github/v/release/GyverLibs/uPID.svg?color=brightgreen)](https://github.com/GyverLibs/uPID/releases/latest/download/uPID.zip)
[![PIO](https://badges.registry.platformio.org/packages/gyverlibs/library/uPID.svg)](https://registry.platformio.org/libraries/gyverlibs/uPID)
[![Foo](https://img.shields.io/badge/Website-AlexGyver.ru-blue.svg?style=flat-square)](https://alexgyver.ru/)
[![Foo](https://img.shields.io/badge/%E2%82%BD%24%E2%82%AC%20%D0%9F%D0%BE%D0%B4%D0%B4%D0%B5%D1%80%D0%B6%D0%B0%D1%82%D1%8C-%D0%B0%D0%B2%D1%82%D0%BE%D1%80%D0%B0-orange.svg?style=flat-square)](https://alexgyver.ru/support_alex/)
[![Foo](https://img.shields.io/badge/README-ENGLISH-blueviolet.svg?style=flat-square)](https://github-com.translate.goog/GyverLibs/uPID?_x_tr_sl=ru&_x_tr_tl=en)  

[![Foo](https://img.shields.io/badge/ПОДПИСАТЬСЯ-НА%20ОБНОВЛЕНИЯ-brightgreen.svg?style=social&logo=telegram&color=blue)](https://t.me/GyverLibs)

# uPID
Light universal library of the PID regulator with optional add-ons above the algorithm
- Limitation of exit
- Choice of direction of regulation
- Proportional to error or change of entry
- Differential error or entry
- Integrated component:
  - Limitation of Back Calculation Integral
  - Limitation of integration by saturation of output
  - Resetting the integral upon reaching the assignment

### Compatibility
Compatible with all platforms

## Contents
- [Use of use](#usage)
- [Versions](#versions)
- [Installation](#install)
- [Bugs and feedback](#feedback)

<a id="usage"></a>

## Use of use
### uPID
Standard class. Modes can be changed during the program, coefficients can be written and read directly into variables.`Kp`, `Ki`, `Kd`.

```cpp
uPID(uint8_t cfg = 0, uint16_t dt = 30);

float Kp = 0, Ki = 0, Kd = 0;
float Kbc = 0;
float setpoint = 0;
float integral = 0;
float outMax = 255;
float outMin = 0;

float getKp();
float getKi();
float getKd();

void setKp(float p);
void setKi(float i);
void setKd(float d);

// configure
void setConfig(uint8_t ncfg);

// flag
void setMode(uPID_cfg mode);

// switch off
void clearMode(uPID_cfg mode);

// set the period of work for ms
void setDt(uint16_t ms);

// Calculate (call with a given period). Return the exit.
float compute(float input);
```

### uPIDfast
Fast and easy version: the mode is set in the template at the compilation stage, and the coefficients can be changed only through set-get. This version is 20 μs faster counted - 67 versus 87 μs (AVR 16 MHz, standard settings).

You can also specify a third-party implementation when creating`float`For example, fixed-point numbers (library)[fixed](https://github.com/GyverLibs/fixed)), which will simplify the code by 1-2 kB and speed up to 40 μs (for processors without FPU).

```cpp
uPIDfast<uint8_t cfg = 0, typename float_t = float>(uint16_t dt = 30);

float_t Kbc = 0;
float_t setpoint = 0;
float_t integral = 0;
float_t outMax = 255;
float_t outMin = 0;

float_t getKp();
float_t getKi();
float_t getKd();

void setKp(float_t p);
void setKi(float_t i);
void setKd(float_t d);

// Set the work period in MS (it takes a long time!)
void setDt(uint16_t ms);

// Calculate (call with a given period). Return the exit.
float_t compute(float_t input);
```

### Setting up
Regulator mode is based on constants separated`|`For example:

```cpp
uPID pid(D_INPUT | P_INPUT | PID_REVERSE);
pid.setConfig(D_INPUT | P_INPUT);
pid.clearMode(P_INPUT);

uPIDfast<D_INPUT | P_INPUT | PID_REVERSE> pidfast;
```

> [!TIP]
> Read more about algorithm modifications and how they affect the regulatory process[PID lesson](https://alexgyver.ru/lessons/pid/).

### Proportional
One of two options:

- `P_ERROR`(By default) proportional to the error. Classical version of the P-component
- `P_INPUT`- proportional to the entrance. Changes the logic of the regulator, is well suited for integrating or slow processes - for example, the regulator controls the speed (signal to the motor), and a position is supplied to the input (encoder on this motor). In this case, the regulator must work in tandem with the I component, i.e. be at least PI - integral will set the main output, and proportional - smooth it out.

### Integral
One of two options:

- `I_KI_OUTSIDE`(by default) - coefficient by integral, classical PID equation
- `I_KI_INSIDE`- the coefficient is included in the integral. It is easier to set up the regulator in real time, but when KI is zeroed, there will be a constant impact of the accumulated amount!

### Limitation of the integral
You can choose in any combination, but`I_BACK_CALC`analog`I_SATURATE`And to include them together makes no sense:

- `I_SATURATE`*Conditional Integration*, disabling integration when saturated output`outMax`and`outMin`must be tuned)
- `I_BACK_CALC`*Back Calculation*, smart integration restriction at output saturation`outMax`and`outMin`must be tuned. Works slower than`I_SATURATE`. Intensity is regulated by coeff- n`Kbc`First you have to choose him as an equal.`Ki`Change and monitor the response of the system
- `I_RESET`Automatic reset of the integral upon reaching the setting

> By "exit saturation" is meant his departure from the range`(outMin.. outMax)`In this case, in an ordinary PID, the integral sum begins to grow uncontrollably in one direction and then returns back for a long time - the so-called *windup*. The library offers several solutions to this problem.

### Differential
One of two options:

- `D_ERROR`Default: Differentiation of error. The classic D-component
- `D_INPUT`- differentiation of entry. Less noise impact, complete absence of throw on D when changing the setting. If the setting changes often and you need a more dynamic behavior of the system in response to this, it is better to use it.`D_ERROR`

### Direction
One of two options:

- `PID_FORWARD`(default) - direct regulator, the regulator output should increase the input (for example, control of heating power, temperature at the regulator input)
- `PID_REVERSE`- reverse regulator, the regulator output should reduce the input (for example, control of cooling power, temperature at the regulator input)

### Examples
```cpp
#include <uPID.h>

const int dt = 30;
uPID pid(D_INPUT | I_SATURATE);
// uPIDfast<D_INPUT | I_SATURATE> pid;

void setup() {
  // pid.Kp = 10;
  // pid.Ki = 20;
  // pid.Kd = 5;

  pid.setKp(10);
  pid.setKi(20);
  pid.setKd(5);

  // pid.Kbc = 0.1;
  pid.setDt(dt);
  pid.outMax = 255;
  pid.outMin = -255;

  pid.setpoint = уставка;
}

void loop() {
  float result = pid.compute(показания_датчика);
  применить(result);
  delay(dt);
}
```

<a id="versions"></a>

## Versions
- v1.0

<a id="install"></a>
## Installation
- The library can be found under the name **uPID** and installed through the library manager in:
    - Arduino IDE
    - Arduino IDE v2
    - PlatformIO
- [Download the library](https://github.com/GyverLibs/uPID/archive/refs/heads/main.zip).zip archive for manual installation:
    - Unpack and put in *C:\Program Files (x86)\Arduino\libraries* (Windows x64)
    - Unpack and put in *C:\Program Files\Arduino\libraries* (Windows x32)
    - Unpack and put in *Documents/Arduino/libraries/ *
    - (Arduino IDE) Automatic installation from .zip: *Sketch/Connect library/Add .ZIP library...* and specify downloaded archive
- Read more detailed instructions for installing libraries[here](https://alexgyver.ru/arduino-first/#%D0%A3%D1%81%D1%82%D0%B0%D0%BD%D0%BE%D0%B2%D0%BA%D0%B0_%D0%B1%D0%B8%D0%B1%D0%BB%D0%B8%D0%BE%D1%82%D0%B5%D0%BA)
### Update
- I recommend always updating the library: new versions fix errors and bugs, as well as optimize and add new features.
- Through the library manager IDE: find the library as when installing and click "Update"
- Manually: **Delete the folder with the old version** and then put the new one in its place. “Replacement” can not be done: sometimes new versions delete files that will remain when replaced and can lead to errors!

<a id="feedback"></a>

## Bugs and feedback
If you find bugs, create **Issue**, or better write to the mail immediately.[alex@alexgyver.ru](mailto:alex@alexgyver.ru)  
The library is open for revision and your **Pull Requests*!

When reporting bugs or incorrect work of the library, it is necessary to specify:
- Library version
- What is used by the IC
- SDK version (for ESP)
- Arduino IDE version
- Are embedded examples that use features and designs that cause bugs in your code working correctly?
- What code was downloaded, what work was expected from it and how it works in reality
- Ideally, attach the minimum code in which the bug is observed. Not a canvas of a thousand lines, but a minimum code.
