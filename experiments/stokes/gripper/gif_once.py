"""Rewrite GIFs to play once and stop on the last frame (drops the looping extension), keeping frame times.

    python3 gif_once.py <gif> [<gif> ...]
"""
import sys

from PIL import Image, ImageSequence


def play_once(path):
    im = Image.open(path)
    frames, durations = [], []
    for f in ImageSequence.Iterator(im):
        durations.append(f.info.get("duration", 100))
        g = f.convert("RGB")
        g.info = {}                    # the source's "loop" would be copied back
        frames.append(g)
    frames[0].save(path, save_all=True, append_images=frames[1:], duration=durations, optimize=True)
    return len(frames)


if __name__ == "__main__":
    for p in sys.argv[1:]:
        n = play_once(p)
        loop = Image.open(p).info.get("loop")
        print(f"{p}: {n} frames, loop extension {'none' if loop is None else loop}")
