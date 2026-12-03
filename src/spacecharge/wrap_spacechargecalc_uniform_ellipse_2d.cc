#include "wrap_spacechargecalc_uniform_ellipse_2d.hh"

#include <cmath>
#include <new>
#include <stdexcept>

#include "SpaceChargeCalcUnifEllipse2DSliceBySlice.hh"
#include "SpaceChargeCalcUnifEllipse2p5D.hh"
#include "pyORBIT_Object.hh"
#include "wrap_bunch.hh"

namespace wrap_spacecharge
{
namespace
{
typedef SpaceChargeCalcUnifEllipse2p5D Calc2p5D;
typedef SpaceChargeCalcUnifEllipse2DSliceBySlice CalcSliced;

template <class T>
T* calculator(PyObject* self)
{
    return static_cast<T*>(reinterpret_cast<pyORBIT_Object*>(self)->cpp_obj);
}

// Runs f, translating C++ exceptions into Python exceptions.
template <class F>
PyObject* guarded(F f)
{
    try
    {
        return f();
    }
    catch (const std::invalid_argument& e)
    {
        PyErr_SetString(PyExc_ValueError, e.what());
    }
    catch (const std::out_of_range& e)
    {
        PyErr_SetString(PyExc_IndexError, e.what());
    }
    catch (const std::bad_alloc&)
    {
        PyErr_NoMemory();
    }
    return NULL;
}

template <class T>
PyObject* newCalculator(PyTypeObject* type, PyObject*, PyObject*)
{
    pyORBIT_Object* self = reinterpret_cast<pyORBIT_Object*>(type->tp_alloc(type, 0));
    if (!self)
        return NULL;
    self->cpp_obj = NULL;
    try
    {
        // Keep the object usable even when a Python subclass overrides __init__.
        self->cpp_obj = new T();
    }
    catch (const std::bad_alloc&)
    {
        Py_DECREF(self);
        return PyErr_NoMemory();
    }
    return reinterpret_cast<PyObject*>(self);
}

template <class T>
void dealloc(pyORBIT_Object* self)
{
    delete static_cast<T*>(self->cpp_obj);
    Py_TYPE(self)->tp_free(reinterpret_cast<PyObject*>(self));
}

// Replaces the C++ calculator, which keeps the old one on failure.
template <class T, class Make>
int reset(pyORBIT_Object* self, Make make)
{
    PyObject* ok = guarded([&]() -> PyObject* {
        T* next = make();
        delete static_cast<T*>(self->cpp_obj);
        self->cpp_obj = next;
        Py_RETURN_NONE;
    });
    if (!ok)
        return -1;
    Py_DECREF(ok);
    return 0;
}

template <class T, int DefaultSlices>
int initSliced(pyORBIT_Object* self, PyObject* args, PyObject* kwds)
{
    int n = 1, slices = DefaultSlices;
    static const char* names[] = {"nEllipses", "nSlices", NULL};
    if (!PyArg_ParseTupleAndKeywords(args, kwds, "|ii", const_cast<char**>(names), &n, &slices))
        return -1;
    return reset<T>(self, [n, slices]() { return new T(n, slices); });
}

Bunch* getBunch(PyObject* obj)
{
    const int valid = PyObject_IsInstance(obj, wrap_orbit_bunch::getBunchType("Bunch"));
    if (valid <= 0)
    {
        if (valid == 0)
            PyErr_SetString(PyExc_TypeError, "bunch must be a Bunch");
        return NULL;
    }
    return static_cast<Bunch*>(reinterpret_cast<pyORBIT_Object*>(obj)->cpp_obj);
}

template <class T>
PyObject* trackBunch(PyObject* self, PyObject* args)
{
    PyObject* obj;
    double length;
    if (!PyArg_ParseTuple(args, "Od:trackBunch", &obj, &length))
        return NULL;
    Bunch* bunch = getBunch(obj);
    if (!bunch)
        return NULL;
    return guarded([&]() -> PyObject* {
        calculator<T>(self)->trackBunch(bunch, length);
        Py_RETURN_NONE;
    });
}

template <class T>
PyObject* bunchAnalysis(PyObject* self, PyObject* args)
{
    PyObject* obj;
    if (!PyArg_ParseTuple(args, "O:bunchAnalysis", &obj))
        return NULL;
    Bunch* bunch = getBunch(obj);
    if (!bunch)
        return NULL;
    return guarded([&]() -> PyObject* {
        calculator<T>(self)->bunchAnalysis(bunch);
        Py_RETURN_NONE;
    });
}

template <class T>
PyObject* getNEllipses(PyObject* self, PyObject*)
{
    return PyLong_FromLong(calculator<T>(self)->getNEllipses());
}

template <class T>
PyObject* getNSlices(PyObject* self, PyObject*)
{
    return PyLong_FromLong(calculator<T>(self)->getNSlices());
}

template <class T>
PyObject* getZLimits(PyObject* self, PyObject*)
{
    double zMin, zMax;
    calculator<T>(self)->getZLimits(zMin, zMax);
    return Py_BuildValue("(dd)", zMin, zMax);
}

template <class T>
PyObject* getLineDensity(PyObject* self, PyObject* args)
{
    double z;
    if (!PyArg_ParseTuple(args, "d:getLineDensity", &z))
        return NULL;
    return PyFloat_FromDouble(calculator<T>(self)->getLineDensity(z));
}

template <class T>
PyObject* calculateField3(PyObject* self, PyObject* args)
{
    double x, y, z, ex, ey;
    if (!PyArg_ParseTuple(args, "ddd:calculateField", &x, &y, &z))
        return NULL;
    if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z))
    {
        PyErr_SetString(PyExc_ValueError, "field coordinates must be finite");
        return NULL;
    }
    calculator<T>(self)->calculateField(x, y, z, ex, ey);
    return Py_BuildValue("(dd)", ex, ey);
}

// The 2.5D calculator fits one transverse shape.
template <class T>
PyObject* getEllipseParameters1(PyObject* self, PyObject* args)
{
    int i;
    if (!PyArg_ParseTuple(args, "i:getEllipseParameters", &i))
        return NULL;
    return guarded([&]() -> PyObject* {
        double a, b, q;
        calculator<T>(self)->getEllipseParameters(i, a, b, q);
        return Py_BuildValue("(ddd)", a, b, q);
    });
}

template <class T>
PyObject* getCenter1(PyObject* self, PyObject*)
{
    double x, y;
    calculator<T>(self)->getCenter(x, y);
    return Py_BuildValue("(dd)", x, y);
}

template <class T>
PyObject* getAngle1(PyObject* self, PyObject*)
{
    return PyFloat_FromDouble(calculator<T>(self)->getAngle());
}

// ---------------------------------------------------------------- slice by slice

PyObject* getEllipseParametersSliced(PyObject* self, PyObject* args)
{
    int slice, i;
    if (!PyArg_ParseTuple(args, "ii:getEllipseParameters", &slice, &i))
        return NULL;
    return guarded([&]() -> PyObject* {
        double a, b, q;
        calculator<CalcSliced>(self)->getEllipseParameters(slice, i, a, b, q);
        return Py_BuildValue("(ddd)", a, b, q);
    });
}

PyObject* getCenterSliced(PyObject* self, PyObject* args)
{
    int slice;
    if (!PyArg_ParseTuple(args, "i:getCenter", &slice))
        return NULL;
    return guarded([&]() -> PyObject* {
        double x, y;
        calculator<CalcSliced>(self)->getCenter(slice, x, y);
        return Py_BuildValue("(dd)", x, y);
    });
}

PyObject* getAngleSliced(PyObject* self, PyObject* args)
{
    int slice;
    if (!PyArg_ParseTuple(args, "i:getAngle", &slice))
        return NULL;
    return guarded([&]() -> PyObject* {
        return PyFloat_FromDouble(calculator<CalcSliced>(self)->getAngle(slice));
    });
}

PyObject* getSliceZ(PyObject* self, PyObject* args)
{
    int slice;
    if (!PyArg_ParseTuple(args, "i:getSliceZ", &slice))
        return NULL;
    return guarded([&]() -> PyObject* {
        return PyFloat_FromDouble(calculator<CalcSliced>(self)->getSliceZ(slice));
    });
}

const char* trackDoc = "trackBunch(bunch, length): apply transverse kicks; lengths in metres.";
const char* analysisDoc = "bunchAnalysis(bunch): fit without kicking.";

PyMethodDef methods2p5D[] = {
    {"trackBunch", trackBunch<Calc2p5D>, METH_VARARGS, trackDoc},
    {"bunchAnalysis", bunchAnalysis<Calc2p5D>, METH_VARARGS, analysisDoc},
    {"calculateField", calculateField3<Calc2p5D>, METH_VARARGS,
     "calculateField(x, y, z): normalized field in lab coordinates, including the line "
     "density at z."},
    {"getLineDensity", getLineDensity<Calc2p5D>, METH_VARARGS,
     "getLineDensity(z): interpolated line density in macro-particles per metre."},
    {"getNEllipses", getNEllipses<Calc2p5D>, METH_NOARGS, "Return the number of fitted ellipses."},
    {"getNSlices", getNSlices<Calc2p5D>, METH_NOARGS, "Return the number of longitudinal bins."},
    {"getZLimits", getZLimits<Calc2p5D>, METH_NOARGS,
     "Return (zMin, zMax) of the longitudinal grid."},
    {"getEllipseParameters", getEllipseParameters1<Calc2p5D>, METH_VARARGS,
     "getEllipseParameters(i): (a, b, signed fraction of the charge) in the principal frame."},
    {"getCenter", getCenter1<Calc2p5D>, METH_NOARGS,
     "Return the fitted transverse centroid (x, y)."},
    {"getAngle", getAngle1<Calc2p5D>, METH_NOARGS,
     "Return the major-axis angle from lab x in radians."},
    {NULL, NULL, 0, NULL}};

PyMethodDef methodsSliced[] = {
    {"trackBunch", trackBunch<CalcSliced>, METH_VARARGS, trackDoc},
    {"bunchAnalysis", bunchAnalysis<CalcSliced>, METH_VARARGS, analysisDoc},
    {"calculateField", calculateField3<CalcSliced>, METH_VARARGS,
     "calculateField(x, y, z): normalized field in lab coordinates."},
    {"getLineDensity", getLineDensity<CalcSliced>, METH_VARARGS,
     "getLineDensity(z): interpolated line density in macro-particles per metre."},
    {"getNEllipses", getNEllipses<CalcSliced>, METH_NOARGS,
     "Return the number of ellipses per slice."},
    {"getNSlices", getNSlices<CalcSliced>, METH_NOARGS, "Return the number of slices."},
    {"getZLimits", getZLimits<CalcSliced>, METH_NOARGS, "Return (zMin, zMax) of the slices."},
    {"getSliceZ", getSliceZ, METH_VARARGS, "getSliceZ(slice): center of the slice."},
    {"getEllipseParameters", getEllipseParametersSliced, METH_VARARGS,
     "getEllipseParameters(slice, i): (a, b, signed particle line density) in the principal "
     "frame of the slice."},
    {"getCenter", getCenterSliced, METH_VARARGS,
     "getCenter(slice): fitted transverse centroid (x, y) of the slice."},
    {"getAngle", getAngleSliced, METH_VARARGS,
     "getAngle(slice): major-axis angle of the slice from lab x in radians."},
    {NULL, NULL, 0, NULL}};

PyTypeObject type2p5D = {PyVarObject_HEAD_INIT(NULL, 0)};
PyTypeObject typeSliced = {PyVarObject_HEAD_INIT(NULL, 0)};

template <class T>
void addType(PyObject* module, PyTypeObject& type, const char* name, const char* fullName,
             const char* doc, initproc init, PyMethodDef* methods)
{
    type.tp_name = fullName;
    type.tp_basicsize = sizeof(pyORBIT_Object);
    type.tp_flags = Py_TPFLAGS_DEFAULT | Py_TPFLAGS_BASETYPE;
    type.tp_doc = doc;
    type.tp_new = newCalculator<T>;
    type.tp_init = init;
    type.tp_dealloc = reinterpret_cast<destructor>(dealloc<T>);
    type.tp_methods = methods;
    if (PyType_Ready(&type) < 0)
        return;
    Py_INCREF(&type);
    PyModule_AddObject(module, name, reinterpret_cast<PyObject*>(&type));
}
} // namespace

void initSpaceChargeCalcUniformEllipse2D(PyObject* module)
{
    addType<Calc2p5D>(module, type2p5D, "SpaceChargeCalcUnifEllipse2p5D",
                      "orbit.core.spacecharge.SpaceChargeCalcUnifEllipse2p5D",
                      "Free-space 2.5D uniform-ellipse space charge solver: one transverse fit, "
                      "kicks weighted by the binned line density. nSlices=1 uses the constant "
                      "line density total/(sqrt(12)*rms(z)), the 2D model; "
                      "SpaceChargeCalcUnifEllipse2p5D(nEllipses=1, nSlices=1).",
                      reinterpret_cast<initproc>(initSliced<Calc2p5D, 1>), methods2p5D);
    addType<CalcSliced>(module, typeSliced, "SpaceChargeCalcUnifEllipse2DSliceBySlice",
                        "orbit.core.spacecharge.SpaceChargeCalcUnifEllipse2DSliceBySlice",
                        "Free-space slice-by-slice uniform-ellipse space charge solver: one "
                        "transverse fit per longitudinal slice; "
                        "SpaceChargeCalcUnifEllipse2DSliceBySlice(nEllipses=1, nSlices=32).",
                        reinterpret_cast<initproc>(initSliced<CalcSliced, 32>), methodsSliced);
}
} // namespace wrap_spacecharge
