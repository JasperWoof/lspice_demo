#ifndef LSPICE_NONLINEAR_PARSE_H
#define LSPICE_NONLINEAR_PARSE_H

#include <list>
#include <map>
#include <string>

#include "../../device/bjt_model.h"
#include "../../device/diode_model.h"
#include "../../device/mos1_model.h"
#include "parse.h"

// nonlinear_parse.h
//
// 这一层把 parser 得到的 Element 列表进一步解释成非线性器件模型库。
// parser 只知道 ".MODEL NM NMOS KP=..." 是一行文本记录；这里负责把
// 这些参数填进 device::DiodeModelParams / device::Mos1ModelParams。

// .MODEL 语句生成的模型库。
// key 使用模型名的大写形式，例如 "DMOD"、"NM"。
struct NonlinearModelLibrary {
    std::map<std::string, device::BjtModelParams> bjtModels;
    std::map<std::string, device::DiodeModelParams> diodeModels;
    std::map<std::string, device::Mos1ModelParams> mos1Models;
};

// 扫描整个网表，收集 .MODEL 语句。
// 目前支持 D/DIODE、NPN/PNP、NMOS、PMOS、MOS/MOS1。
NonlinearModelLibrary buildNonlinearModelLibrary(const std::list<Element>& circuit);

// 根据器件实例找到对应模型，并叠加实例参数。
// 例如：
//   D1 out 0 DMOD AREA=2
//   M1 d g s b NM W=10u L=1u
//
// 返回值是“这一只实例最终使用的参数”，不会修改模型库里的默认模型。
device::DiodeModelParams diodeParamsForInstance(const Element& diode,
                                                const NonlinearModelLibrary& models);
device::BjtModelParams bjtParamsForInstance(const Element& bjt,
                                            const NonlinearModelLibrary& models);
device::Mos1ModelParams mos1ParamsForInstance(const Element& mos,
                                              const NonlinearModelLibrary& models);

#endif
