# SGL

SGL (Sequential Graphic Library) is a sequential graphic library that does not leverage the GPU in any ways. The first prototype of this library is made in JavaScript using the Canvas2DRenderingContext for HTML canvas. It is made for learning purpose and not for heavy complex rendering.

This project is a prototype, it prioritizes code fluency for begginers to better understand the core mechanics of 3D rendering instead of aiming for performance. This prototype will be remodeled and ported to better technologies over time to improve it's core architecture for better performance and more features.

## ✅ The current project includes these features:
- Scene and meshes creation through primitives such as the Vertex or Triangle class
- Each triangle can have a unique color
- Z depth-buffer (per-pixel)

## ❌ What the project does not include (due to unoptimized and high level rendering):
- Lighting
- Textures
- Color blending

# Other related projects

[RustSGL](https://github.com/mrjacksonsapien/RustSGL) is my first port of this project, written in Rust. It keeps the same interface, renders much faster using SIMD instructions and multiple threads, and already adds lighting and textures. Color blending is planned next. It is still a work in progress.
