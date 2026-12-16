#ifndef TORCHSCRIPTMODULE_H
#define TORCHSCRIPTMODULE_H

#include <QObject>
#include <QStringList>

class TorchScriptModule : public QObject
{
  Q_OBJECT
public:
  explicit TorchScriptModule(QObject *parent = nullptr);
  ~TorchScriptModule();
  void Load(const QString& fn);
  void Run(QVector<float*> in_ptr, float* output, int mat_size, bool b3D);

  int GetDimensions();

  // Inference device: "cpu", "mps" (Apple GPU), "cuda", or "auto" (best available).
  // Devices that can run on this machine/libtorch build, e.g. ("cpu", "mps").
  static QStringList GetAvailableDevices();
  // Sets the device for the next Load(); if a model is already loaded it is moved there.
  // Returns false (and keeps the current device) if the device is not available.
  // Note: only a device-independent model file (e.g. *_universal_ts.pt) can switch devices
  // after loading; a file traced for one device keeps failing on others.
  bool SetDevice(const QString& dev);
  // Device in use ("cpu", "mps", "cuda").
  QString GetDevice() { return m_strDevice; }

signals:
  void Finished();

private:
  void* m_module;
  bool    m_bLoaded;
  QString m_strRequestedDevice;   // what the caller asked for ("" = env var FREEVIEW_TORCH_DEVICE / auto)
  QString m_strDevice;            // what is actually used
};

#endif // TORCHSCRIPTMODULE_H
