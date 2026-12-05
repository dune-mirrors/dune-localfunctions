// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:
// SPDX-FileCopyrightInfo: Copyright © DUNE Project contributors, see file LICENSE.md in module root
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception
#ifndef DUNE_LOCALFUNCTIONS_LOBATTO_CACHE_HH
#define DUNE_LOCALFUNCTIONS_LOBATTO_CACHE_HH

#include <map>
#include <memory>
#include <mutex>

namespace Dune {
namespace Impl {

  /**
   * \brief Global cache of immutable data of the Lobatto elements, safe for concurrent use
   *
   * The value of a key is computed on first use and shared by all later users. Concurrent
   * first uses of the same key compute it once, while the others wait. If the computation
   * throws, the exception is passed to the caller and the next use of the key tries again.
   * Entries are never removed, so references to them stay valid for the lifetime of the
   * program, and the memory grows with the number of distinct keys.
   *
   * \tparam Key  Ordered key type (`operator<`)
   * \tparam T    Type of the cached values
   */
  template<class Key, class T>
  class LobattoCache
  {
    struct Entry
    {
      std::once_flag initialized;
      std::shared_ptr<const T> value;
    };

  public:
    //! The value of `key`, computed by `compute()` (returning a pointer to `T`) on first use
    template<class Compute>
    static const std::shared_ptr<const T>& get (const Key& key, Compute&& compute)
    {
      Entry& entry = findOrInsert(key);
      std::call_once(entry.initialized, [&] { entry.value = compute(); });
      return entry.value;
    }

  private:
    static Entry& findOrInsert (const Key& key)
    {
      static std::mutex mutex;
      static std::map<Key, Entry> entries;
      std::lock_guard lock(mutex);
      return entries.try_emplace(key).first->second;
    }
  };

}} // end namespace Dune::Impl

#endif // DUNE_LOCALFUNCTIONS_LOBATTO_CACHE_HH
