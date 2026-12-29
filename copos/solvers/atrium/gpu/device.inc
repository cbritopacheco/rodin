  // Copies between the host and the device. Included verbatim inside the anonymous
  // namespace of the drivers, which declare Real, Memory and RealView.

  /// @brief Uploads host values. @return Device copy.
template <class T>
::Kokkos::View<T*, Memory> upload(const std::string& name, const T* data, size_t n)
{
  ::Kokkos::View<T*, Memory> device(
    ::Kokkos::view_alloc(name, ::Kokkos::WithoutInitializing), n);
  ::Kokkos::View<const T*, ::Kokkos::HostSpace, ::Kokkos::MemoryUnmanaged> host(data, n);
  ::Kokkos::deep_copy(device, host);
  return device;
}

  /// @brief Copies a device view to the host. @return Host copy.
template <class T>
std::vector<T> download(const ::Kokkos::View<T*, Memory>& device)
{
  std::vector<T> res(device.extent(0));
  ::Kokkos::View<T*, ::Kokkos::HostSpace, ::Kokkos::MemoryUnmanaged> host(
    res.data(), res.size());
  ::Kokkos::deep_copy(host, device);
  return res;
}
