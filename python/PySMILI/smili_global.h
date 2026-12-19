/*
  This file is part of SMILI.
*/
#ifndef SMILI_PYTHON_BINDINGS_GLOBAL_H
#define SMILI_PYTHON_BINDINGS_GLOBAL_H

#pragma once

// Make Qt "signals:", "slots:" visible as access specifiers for Shiboken6/Clang
#ifndef QT_ANNOTATE_ACCESS_SPECIFIER
  #define QT_ANNOTATE_ACCESS_SPECIFIER(a) __attribute__((annotate(#a)))
#endif

// Standard & Qt headers used across wrapped signatures
#include <cstdint>
#include <string>
#include <vector>
#include <QByteArray>

// Ensure VTK_MAJOR_VERSION and ITK_VERSION_MAJOR are always defined when
// shiboken6 parses headers (shiboken6 does not inherit directory add_definitions).
#include <vtkVersionMacros.h>
#include <itkConfigure.h>
#ifndef ITK_REVIEW
  #define ITK_REVIEW 1
#endif

// Qt/VTK widget base class required for milxQtWindow inheritance
#if VTK_MAJOR_VERSION <= 8
  #include <QVTKWidget.h>
#else
  #include <QVTKOpenGLNativeWidget.h>
#endif

// SMILI milxQt public classes (direct VTK data-class wrapping is intentionally dropped)
#include "milxQtWindow.h"
#include "milxQtRenderWindow.h"
#include "milxQtModel.h"
#include "milxQtImage.h"
#include "milxQtFile.h"
#include "milxQtPlot.h"
#include "milxQtMain.h"

#endif // SMILI_PYTHON_BINDINGS_GLOBAL_H
