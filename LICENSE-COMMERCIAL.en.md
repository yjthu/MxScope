# MxScope Commercial Licence and Services (Key Terms)

> These are the **key terms** describing the commercial licence and services. A formal
> licence takes effect only through a written agreement signed by both parties.
>
> Licensor: Imaging Core Facility of Tsinghua University
> Contact: yanlizhang12@mail.tsinghua.edu.cn · +86-010-62772736 / +86-010-62783170

## 0. Relationship to the open-source licence (read first)

MxScope source code is released under **GPL-3.0-or-later** (see `LICENSE` and
`NOTICE.md`): anyone — including companies — may use, modify and redistribute it **free
of charge**, provided the GPL is respected (share corresponding source on redistribution,
keep notices, add no further restrictions). **Payment is not a precondition for use.**

This document describes **optional paid options** on top of the GPL: a commercial licence
(for closed-source integration/OEM where you do not want GPL redistribution obligations)
and commercial services (SLA, support, deployment, training, custom development). If you
can comply with the GPL, you need no commercial licence.

## 1. When a commercial licence or service is useful

- You want to integrate the Software (or a modified version) into a **closed-source /
  proprietary** product, instrument software or cloud platform without releasing the
  corresponding source under the GPL (OEM / embedded);
- You need a **commercial SLA, priority support, deployment, training or custom work**;
- You want the official commercial installer (30-day trial) with commercial updates;
- You need contractual liability caps, confidentiality, acceptance and deliverables.

> Note: a commercial licence covers the Licensor's own code only. Third-party
> components bundled with the installer (such as `leidenalg`, `igraph`, `harmonypy`)
> keep their own licences; before closed-source delivery the licensee should confirm
> compliance as listed in `THIRD-PARTY.md`. Component replacement services can be
> arranged separately.

## 2. Licensing models and pricing dimensions

| Model | Description | Pricing basis |
|---|---|---|
| Node-locked | Bound to one machine / one deployment instance | Annual fee per instance |
| Seat | N named users within one organization | Annual fee per seat |
| Site | Unlimited seats for a single legal entity | Annual fee per institution |
| OEM / embedded | Integrated into a product sold to end users | Per-unit royalty or revenue share, by negotiation |
| SaaS | Operated by the licensee for external users | Annual fee + usage, by negotiation |

## 3. Rights granted by default

- install, use and modify internally within the agreed quantity and term (under a
  commercial licence, closed-source use of the Licensor's own code as agreed, free of
  GPL redistribution obligations);
- make backup copies within the licensed organization;
- receive updates and support within the agreed scope (Section 7).

## 4. Restrictions (not granted by default)

- redistribution, resale, rental or offering the Software under the Licensor's name
  beyond the agreed scope;
- removing copyright, licence or third-party notices;
- disclosing licence keys, licence files or customer data to third parties;
- use contrary to applicable law or ethics-review requirements (including clinical
  diagnostic decision-making).

## 5. Machine binding and licence files

- Commercial licences default to an **offline licence file**: issued by the Licensor,
  bound to the licensed machine's fingerprint (hash of hostname + board/disk serial +
  primary MAC), with term and licence model encoded inside.
- Hardware replacement or server migration may be re-issued within the term.
- The licence file contains no user data — only organization name, machine fingerprint,
  term and feature flags.
- The official installer offers a **30-day trial**; after expiry only *new analysis
  submissions* are blocked — existing results remain readable and exportable.

## 6. Third-party compliance

- Open-source use (including in-house commercial use and hosted services) must comply
  with the GPL and the licences of third-party components listed in `THIRD-PARTY.md`.
- Before closed-source commercial delivery, the licensee must ensure all third-party
  components (especially GPL `leidenalg` / `igraph` / `harmonypy`, LGPL `paramiko` and
  MPL-2.0 packages) are used compliantly.
- This document is not legal advice.

## 7. Support and updates

| Item | Default |
|---|---|
| Response time | Within 2 business days (commercial SLA available) |
| Channel | Email / issue tracker / remote support |
| Updates | Updates within the same major version, free during the term |
| Training / deployment / customisation | Optional, quoted separately |

## 8. Warranty and liability

- Provided "AS IS"; no guarantee as to the biological correctness of analysis results;
- Aggregate liability is capped at the fees paid during the then-current term;
- No liability for indirect damages or data loss arising from use of the Software,
  except where mandatory law provides otherwise.

## 9. Publication and attribution

Commercial use does not require citation in papers, but the licensee may not claim that
the Software was independently developed by the licensee. Academic users are encouraged
to cite the software name, version and project URL.

---

**Contact**: yanlizhang12@mail.tsinghua.edu.cn · +86-010-62772736 / +86-010-62783170
**Version**: 1.0.0 · 2026-12-20

---

## Appendix A: request and activate in the UI (official build, no command line)

1. Start the official installer; the top bar shows "Trial · N days". After expiry it
   turns red: "License required".
2. Clicking the badge opens the License dialog: enter organisation, pick edition
   (academic / commercial), and the dialog builds:
   ```
   MxScope License Request
   org: Example University
   edition: academic
   machine: e2e379a233263cf36baf0646e40f585f
   date: 2026-12-06
   ```
   Click "Copy request" and send it to the licensor.
3. The licensor issues `license.json` (Appendix B) and returns it.
4. The customer pastes it into the same dialog (or "Choose file…") and clicks "Activate" —
   signature and machine fingerprint only, no network.
5. The badge turns green: "Academic · 365 days".

After expiry only **new analysis submissions** are blocked (RNA / protein / joint /
modules); existing results remain readable and exportable. (GPL use does not depend on
this licence file: you can build and modify from source.)

## Appendix B: offline licence file

Licensing uses an **offline licence file**: the Licensor issues `license.json`; the
application verifies the signature with its built-in public key and checks the machine
fingerprint, with no network access.

**Request and issue**

1. In the licence dialog (top right of the application), enter the organization and
   edition, then copy the request text — it already contains the organization and the
   machine fingerprint.
2. The Licensor generates `license.json` from the request and returns it. A licence can be
   bound to one machine, or issued as an institutional licence not bound to a single
   machine (the number of installations is governed by the contract).

**Activate and check**

- Paste `license.json` into the licence dialog (or choose the file) and click Activate.
- `GET /api/v1/license` shows organization, edition and expiry.
- Signature and fingerprint checks run locally, with no network access.

**Changing machines**: a bound licence can be re-issued after hardware replacement or
migration; an institutional licence is not bound to a single machine.
