"""Export native focus and motion for the eleven frozen configurations."""
from export_final_native_results import DESIGN, NATIVE, frozen_hash
from phase3_zoom_validation import summary
from zos_connect import connect


def main():
    frozen_hash()
    destination = NATIVE / 'validation'
    with connect(DESIGN) as (system, api):
        summary(system, api, destination)
    frozen_hash()


if __name__ == '__main__':
    main()
