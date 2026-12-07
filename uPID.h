#pragma once
#include <stdint.h>

// uPID_cfg
enum uPID_cfg : uint8_t {
    P_ERROR = 0,             // пропорционально ошибке (по умолч.)
    P_INPUT = (1 << 0),      // пропорционально вводу D_INPUT или ошибке D_ERROR. Для интегрирующих процессов
    I_KI_OUTSIDE = 0,        // Ki снаружи интеграла (по умолч.)
    I_KI_INSIDE = (1 << 1),  // Ki внутри интеграла
    I_BACK_CALC = (1 << 2),  // Back Calculation, ограничение интегрирования регулируется коэф-м Kbc (по умолч. выбирать равным Ki)
    I_SATURATE = (1 << 3),   // Conditional Integration, отключение интегрирования при насыщении выхода
    I_RESET = (1 << 4),      // сброс интеграла при достижении уставки
    D_INPUT = (1 << 5),      // дифференциально входу
    D_ERROR = 0,             // дифференциально ошибке (по умолч.)
    PID_FORWARD = 0,         // прямое направление (по умолч.)
    PID_REVERSE = (1 << 6),  // обратное направление
};

// uPID
class uPID {
   public:
    uPID(uint8_t cfg = 0, uint16_t dt = 30) : cfg(cfg) {
        setDt(dt);
    }

    float Kp = 0, Ki = 0, Kd = 0;
    float Kbc = 0;
    float setpoint = 0;
    float integral = 0;
    float outMax = 255;
    float outMin = 0;

    float getKp() const { return Kp; }
    float getKi() const { return Ki; }
    float getKd() const { return Kd; }

    void setKp(float p) { Kp = p; }
    void setKd(float d) { Kd = d; }
    void setKi(float i) {
        Ki = i;
        if (i == 0) integral = 0;
    }

    // получить предыдущий вход
    float getPrevInput() const {
        return is(D_INPUT) ? _prev : setpoint - _prev;
    }

    // установить конфиг
    void setConfig(uint8_t ncfg) { cfg = ncfg; }

    // включить флаг
    void setMode(uPID_cfg mode) { cfg |= mode; }

    // выключить флаг
    void clearMode(uPID_cfg mode) { cfg &= ~mode; }

    // прочитать флаг
    bool getMode(uPID_cfg mode) const { return cfg & mode; }

    // установить период работы в мс
    void setDt(uint16_t ms) {
        if (!ms) ms = 1;
        _dt = ms / 1000.0f;
        _dt_i = 1.0f / _dt;
    }

    // вычислить (вызывать с заданным периодом). Вернёт выход
    float compute(float input) {
        float error = setpoint - input;
        float deriv = is(D_INPUT) ? (_prev - input) : (error - _prev);
        _prev = is(D_INPUT) ? input : error;

        if (_first) _first = false, deriv = 0;

        if (is(PID_REVERSE)) {
            error = -error;
            deriv = -deriv;
        }

        if (is(I_RESET) && ((!is(PID_REVERSE) && input >= setpoint) || (is(PID_REVERSE) && input <= setpoint))) integral = 0;

        float output = (is(P_INPUT) ? (is(PID_REVERSE) ? Kp * input : -Kp * input) : Kp * error) +
                       (is(I_KI_INSIDE) ? integral : Ki * integral) + Kd * deriv * _dt_i;

        if (output >= outMax) {
            if (is(I_BACK_CALC) && Kbc) error += (outMax - output) * Kbc;
            output = outMax;
            if (is(I_SATURATE) && error > 0) return output;
        } else if (output <= outMin) {
            if (is(I_BACK_CALC) && Kbc) error += (outMin - output) * Kbc;
            output = outMin;
            if (is(I_SATURATE) && error < 0) return output;
        }

        if (Ki != 0) integral += is(I_KI_INSIDE) ? (Ki * error * _dt) : (error * _dt);

        return output;
    }

    uint8_t cfg = 0;

   private:
    float _prev = 0;
    float _dt, _dt_i;
    bool _first = true;

    inline bool is(uint8_t mode) const {
        return cfg & mode;
    }
};

// uPIDfast
template <uint8_t cfg = 0, typename float_t = float, typename data_t = float>
class uPIDfast {
    static constexpr bool _backCalc = cfg & I_BACK_CALC;
    static constexpr bool _satur = cfg & I_SATURATE;
    static constexpr bool _pInput = cfg & P_INPUT;
    static constexpr bool _rev = cfg & PID_REVERSE;
    static constexpr bool _dInput = cfg & D_INPUT;
    static constexpr bool _rst = cfg & I_RESET;
    static constexpr bool _inside = cfg & I_KI_INSIDE;

   public:
    uPIDfast(uint16_t dt = 30) : _dt((dt ? dt : 1) / float_t(1000)) {}

    float_t Kbc = 0;
    float_t integral = 0;
    data_t setpoint = 0;
    data_t outMax = 255;
    data_t outMin = 0;

    float_t getKp() const { return Kp; }
    float_t getKi() const { return Ki / _dt; }
    float_t getKd() const { return Kd * _dt; }

    // прочитать флаг
    bool getMode(uPID_cfg mode) const { return cfg & mode; }

    data_t getPrevInput() const {
        return _dInput ? _prev : setpoint - _prev;
    }

    void setKp(float_t p) { Kp = p; }
    void setKd(float_t d) { Kd = d / _dt; }
    void setKi(float_t i) {
        Ki = i * _dt;
        if (i == 0) integral = 0;
    }

    // установить период работы в мс
    void setDt(uint16_t ms) {
        if (!ms) ms = 1;
        float_t dt = ms / float_t(1000);
        float_t r = dt / _dt;
        _dt = dt;
        Ki *= r;
        Kd /= r;
    }

    // вычислить (вызывать с заданным периодом). Вернёт выход
    data_t compute(data_t input) {
        data_t error = setpoint - input;
        data_t deriv = _dInput ? (_prev - input) : (error - _prev);
        _prev = _dInput ? input : error;

        if (_first) _first = false, deriv = 0;

        if (_rev) {
            error = -error;
            deriv = -deriv;
        }

        if (_rst && ((!_rev && input >= setpoint) || (_rev && input <= setpoint))) integral = 0;

        float_t output = (_pInput ? (_rev ? Kp * input : -Kp * input) : Kp * error) +
                         (_inside ? integral : Ki * integral) + Kd * deriv;

        if (output >= outMax) {
            if (_backCalc && Kbc) error += (outMax - output) * Kbc;
            output = outMax;
            if (_satur && error > 0) return output;
        } else if (output <= outMin) {
            if (_backCalc && Kbc) error += (outMin - output) * Kbc;
            output = outMin;
            if (_satur && error < 0) return output;
        }

        if (Ki != 0) integral += _inside ? (Ki * error) : float_t(error);

        return output;
    }

   private:
    float_t Kp = 0, Ki = 0, Kd = 0;
    float_t _dt;
    data_t _prev = 0;
    bool _first = true;
};
