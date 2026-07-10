#ifndef LSPICE_DIODE_MODEL_H
#define LSPICE_DIODE_MODEL_H

#include <cmath>

namespace device {

// DiodeModelParams 保存 diode .MODEL 参数。
// 目标是贴近 ngspice Level-1 diode DC 模型；接口形式和 solver 解耦。
struct DiodeModelParams {
    double is = 1e-14;          // saturation current
    double n = 1.0;             // emission coefficient
    double bv = 0.0;            // breakdown voltage, 0 = no breakdown
    double gmin = 1e-12;        // numerical conductance floor
};

// 当前工作点下的 diode companion model。
//
// 对 diode voltage vd = Vp - Vm：
//   id  = 当前工作点电流
//   gd  = d(id)/d(vd)
//   ieq = id - gd*vd
//
// stamp 时等效为：
//   p/m 之间一个 gd 电导
//   p -> m 一个 ieq 电流源
struct DiodeLinearization {
    double vd = 0.0;   // diode voltage Vp - Vm
    double id = 0.0;   // diode current (forward positive)
    double gd = 0.0;   // small-signal conductance
    double ieq = 0.0;  // equivalent current for linearized stamp
};

// 在给定端电压和温度下计算 diode DC 线性化结果。
DiodeLinearization linearizeDiode(double vp, double vm,
                                  const DiodeModelParams& model,
                                  double temperature = 300.0);

} // namespace device

#endif // LSPICE_DIODE_MODEL_H
