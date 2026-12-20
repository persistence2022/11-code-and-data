from pathlib import Path
import csv
import sys
import numpy as np


def envelope(source):

    n, r = 32, .540
    a, b, d, m = .080, .055, .970, .65
    p, mu = 355000., .35
    amp = max(1.1, m*(a+b)/a)
    assert m*(a+b)*r < a*d
    th = np.arange(n)*(2*np.pi/n)
    y, z = r*np.cos(th), r*np.sin(th)


    axial = np.vstack([np.ones(n), z, -y])
    shear = np.vstack([np.r_[np.ones(n), np.zeros(n)],
                       np.r_[np.zeros(n), np.ones(n)], np.r_[-z, y]])
    with source.open(encoding='utf-8-sig') as f:
        rows = list(csv.DictReader(f))
    def data(*names):
        return np.asarray([[float(row[k]) for k in names] for row in rows])
    fm = data('Fx_N', 'My_Nm', 'Mz_Nm')
    vt = data('Fy_N', 'Fz_N', 'Mx_Nm')
    tension = fm @ np.linalg.pinv(axial).T
    sv = vt @ np.linalg.pinv(shear).T
    np.testing.assert_allclose(tension @ axial.T, fm, atol=1e-7, rtol=1e-11)
    np.testing.assert_allclose(sv @ shear.T, vt, atol=1e-7, rtol=1e-11)

    coeff = np.fft.rfft(tension, axis=1, norm="forward")
    t = amp*np.maximum(0., coeff[:, 0].real + 2*np.abs(coeff[:, 1]))
    vy, vz = sv[:, :n], sv[:, n:]
    av = np.hypot(vy.mean(axis=1), vz.mean(axis=1))
    rot = np.hypot(vy-vy.mean(axis=1, keepdims=True), vz-vz.mean(axis=1, keepdims=True))
    v = av + rot.mean(axis=1)
    eta = t/(.8*p) + v/(.9*mu*p)

    point = (amp*np.maximum(0., tension)/(.8*p) +
             np.hypot(vy,vz)/(.9*mu*p)).max(axis=1)
    assert np.all(point <= eta + 1e-10)
    target = data('Tension', 'Shear', 'BoltInteraction')
    error = np.abs(np.stack([t,v,eta],axis=1)-target).max(axis=0)
    assert np.all(error < np.array([1e-6,1e-6,1e-10]))
    return (len(rows), float(eta.max()), float(point.max())), error


def generate(source, dest):
    if dest.exists():
        raise FileExistsError('Choose a new output directory')
    errors, ratios, rings = [], [], []
    for i in range(1,66):
        folder = source / f'Wall{i:02d}'
        with (folder/'ratios.csv').open(encoding='utf-8-sig') as f:
            row, = csv.DictReader(f)
        (count, eta, point), error = envelope(folder/'actions.csv')
        assert abs(float(row['FlangeBolt'])-eta) < 1e-10
        errors.append(error)
        ratios.append(row)
        rings.append(dict(Anchor=row['Anchor'],Offset_mm=row['Offset_mm'],
                          EndCasePairs=count,RingEnvelope=eta,SameBolt=point))
    dest.mkdir()
    for name, records in [('walls',ratios),('rings',rings)]:
        with (dest/(name+'.csv')).open('w',encoding='utf-8', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(records[0]))
            w.writeheader()
            w.writerows(records)
    print('Maximum absolute differences (N, N, dimensionless)', np.max(errors,axis=0))


if __name__=='__main__':
    generate(Path(sys.argv[1]), Path(sys.argv[2]))
