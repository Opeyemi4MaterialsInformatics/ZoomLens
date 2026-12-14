"""Audit rays and physical clearance on the frozen final model."""
from export_final_native_results import DESIGN, NATIVE, frozen_hash
from phase3_dense_ray_validation import audit
from zos_connect import connect


def main():
    frozen_hash()
    destination = NATIVE / 'validation'
    destination.mkdir(parents=True, exist_ok=True)
    with connect(DESIGN) as (system, api):
        audit(system, api, destination)
    frozen_hash()


if __name__ == '__main__':
    main()
