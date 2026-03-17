#include "opsin_sim.h"

#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <string.h>

#include "raylib.h"

typedef enum Stage {
    STAGE_READY = 0,
    STAGE_ISOMERIZING,
    STAGE_SIGNALING,
    STAGE_RECOVERY
} Stage;

typedef struct Layout {
    Rectangle header;
    Rectangle scene;
    Rectangle model;
    Rectangle footer;
    Rectangle slider;
    Rectangle fire_button;
    Rectangle auto_button;
    Rectangle reset_button;
    Rectangle help_button;
} Layout;

typedef struct RetinalAtom {
    Vector3 position;
    char element;
} RetinalAtom;

typedef struct RetinalBond {
    int a;
    int b;
    int order;
} RetinalBond;

typedef struct Simulation {
    Stage stage;
    float stage_time;
    float wavelength_nm;
    float activation_strength;
    bool autoplay;
    float autoplay_timer;
    bool photon_active;
    Vector2 photon_position;
    Vector2 photon_velocity;
    float photon_radius;
    float flash_strength;
    float miss_strength;
    float chromophore_progress;
    float receptor_activation;
    float cascade_progress;
    float transducin_progress;
    float pde_progress;
    float cgmp_fraction;
    float channel_open;
    float membrane_mv;
    bool slider_dragging;
    float camera_yaw;
    float camera_pitch;
    float camera_radius;
    float auto_spin;
    bool help_visible;
    RenderTexture2D model_target;
    bool model_target_ready;
    int model_target_width;
    int model_target_height;
} Simulation;

static const float kLambdaMin = 380.0f;
static const float kLambdaMax = 700.0f;
static const float kLambdaPeak = 500.0f;
static const float kPhotonSpeed = 820.0f;

static const RetinalAtom kRetinalAllTrans[] = {
    {{ 8.7049f, -1.1237f,  0.6412f}, 'O'},
    {{-4.5389f,  0.8655f,  0.3849f}, 'C'},
    {{-5.9341f,  0.1864f,  0.3140f}, 'C'},
    {{-5.8892f, -1.2663f,  0.7527f}, 'C'},
    {{-3.4322f, -0.0455f, -0.1964f}, 'C'},
    {{-4.9519f, -2.0545f, -0.1496f}, 'C'},
    {{-3.6406f, -1.3604f, -0.4585f}, 'C'},
    {{-4.2148f,  1.1952f,  1.8602f}, 'C'},
    {{-4.6713f,  2.1943f, -0.3987f}, 'C'},
    {{-2.1452f,  0.5928f, -0.4196f}, 'C'},
    {{-2.6368f, -2.3078f, -1.0741f}, 'C'},
    {{-0.9729f,  0.0016f, -0.1375f}, 'C'},
    {{ 0.3573f,  0.5792f, -0.3330f}, 'C'},
    {{ 0.4314f,  1.9762f, -0.9060f}, 'C'},
    {{ 1.5117f, -0.0553f, -0.0335f}, 'C'},
    {{ 2.8738f,  0.4244f, -0.1876f}, 'C'},
    {{ 3.9448f, -0.3151f,  0.1525f}, 'C'},
    {{ 5.3470f,  0.0840f,  0.0342f}, 'C'},
    {{ 5.6362f,  1.4589f, -0.5235f}, 'C'},
    {{ 6.3923f, -0.6896f,  0.3876f}, 'C'},
    {{ 7.8287f, -0.3403f,  0.2909f}, 'C'},
};

static const RetinalBond kRetinalBonds[] = {
    {0, 20, 2},
    {1, 2, 1},
    {1, 4, 1},
    {1, 7, 1},
    {1, 8, 1},
    {2, 3, 1},
    {3, 5, 1},
    {4, 6, 2},
    {4, 9, 1},
    {5, 6, 1},
    {6, 10, 1},
    {9, 11, 2},
    {11, 12, 1},
    {12, 13, 1},
    {12, 14, 2},
    {14, 15, 1},
    {15, 16, 2},
    {16, 17, 1},
    {17, 18, 1},
    {17, 19, 2},
    {19, 20, 1},
};

static float clamp01(float value) {
    if (value < 0.0f) {
        return 0.0f;
    }
    if (value > 1.0f) {
        return 1.0f;
    }
    return value;
}

static float clampf(float value, float min_value, float max_value) {
    if (value < min_value) {
        return min_value;
    }
    if (value > max_value) {
        return max_value;
    }
    return value;
}

static float lerpf(float a, float b, float t) {
    return a + (b - a) * t;
}

static float smooth01(float t) {
    t = clamp01(t);
    return t * t * (3.0f - 2.0f * t);
}

static float ease_out_cubic(float t) {
    t = clamp01(t);
    float inv = 1.0f - t;
    return 1.0f - (inv * inv * inv);
}

static float remap(float value, float in_min, float in_max, float out_min, float out_max) {
    if (fabsf(in_max - in_min) < 0.0001f) {
        return out_min;
    }
    float t = (value - in_min) / (in_max - in_min);
    return lerpf(out_min, out_max, t);
}

static Vector2 vec2_lerp(Vector2 a, Vector2 b, float t) {
    return (Vector2){
        lerpf(a.x, b.x, t),
        lerpf(a.y, b.y, t),
    };
}

static Vector3 vec3_add(Vector3 a, Vector3 b) {
    return (Vector3){a.x + b.x, a.y + b.y, a.z + b.z};
}

static Vector3 vec3_sub(Vector3 a, Vector3 b) {
    return (Vector3){a.x - b.x, a.y - b.y, a.z - b.z};
}

static Vector3 vec3_scale(Vector3 v, float s) {
    return (Vector3){v.x * s, v.y * s, v.z * s};
}

static float vec3_length(Vector3 v) {
    return sqrtf(v.x * v.x + v.y * v.y + v.z * v.z);
}

static Vector3 vec3_normalize(Vector3 v) {
    float length = vec3_length(v);
    if (length < 0.00001f) {
        return (Vector3){0.0f, 0.0f, 0.0f};
    }
    return vec3_scale(v, 1.0f / length);
}

static float vec3_dot(Vector3 a, Vector3 b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

static Vector3 vec3_cross(Vector3 a, Vector3 b) {
    return (Vector3){
        a.y * b.z - a.z * b.y,
        a.z * b.x - a.x * b.z,
        a.x * b.y - a.y * b.x,
    };
}

static Vector3 vec3_rotate_axis_angle(Vector3 point, Vector3 origin, Vector3 axis, float angle) {
    Vector3 unit_axis = vec3_normalize(axis);
    Vector3 relative = vec3_sub(point, origin);

    float c = cosf(angle);
    float s = sinf(angle);

    Vector3 term1 = vec3_scale(relative, c);
    Vector3 term2 = vec3_scale(vec3_cross(unit_axis, relative), s);
    Vector3 term3 = vec3_scale(unit_axis, vec3_dot(unit_axis, relative) * (1.0f - c));

    return vec3_add(origin, vec3_add(term1, vec3_add(term2, term3)));
}

static Vector3 vec3_lerp(Vector3 a, Vector3 b, float t) {
    return (Vector3){
        lerpf(a.x, b.x, t),
        lerpf(a.y, b.y, t),
        lerpf(a.z, b.z, t),
    };
}

static Layout make_layout(int width, int height) {
    Layout layout = {0};
    const float margin = 24.0f;
    const float gap = 18.0f;
    const float header_h = 96.0f;
    const float footer_h = 188.0f;
    float content_h = (float)height - margin * 2.0f - header_h - footer_h - gap * 2.0f;
    float model_w = fmaxf(360.0f, ((float)width - margin * 2.0f - gap) * 0.33f);
    float scene_w = (float)width - margin * 2.0f - gap - model_w;

    if (scene_w < 640.0f) {
        model_w = 360.0f;
        scene_w = (float)width - margin * 2.0f - gap - model_w;
    }

    layout.header = (Rectangle){margin, margin, (float)width - margin * 2.0f, header_h};
    layout.scene = (Rectangle){margin, layout.header.y + layout.header.height + gap, scene_w, content_h};
    layout.model = (Rectangle){layout.scene.x + layout.scene.width + gap, layout.scene.y, model_w, content_h};
    layout.footer = (Rectangle){margin, layout.scene.y + content_h + gap, (float)width - margin * 2.0f, footer_h};
    layout.slider = (Rectangle){layout.footer.x + 24.0f, layout.footer.y + 146.0f, layout.footer.width - 48.0f, 20.0f};
    layout.fire_button = (Rectangle){layout.footer.x + 24.0f, layout.footer.y + 26.0f, 170.0f, 42.0f};
    layout.auto_button = (Rectangle){layout.footer.x + 208.0f, layout.footer.y + 26.0f, 170.0f, 42.0f};
    layout.reset_button = (Rectangle){layout.footer.x + 392.0f, layout.footer.y + 26.0f, 170.0f, 42.0f};
    layout.help_button = (Rectangle){layout.footer.x + 576.0f, layout.footer.y + 26.0f, 170.0f, 42.0f};

    return layout;
}

static Color color_alpha(Color color, float alpha) {
    return Fade(color, clamp01(alpha));
}

static Vector2 receptor_center(Rectangle scene) {
    return (Vector2){
        scene.x + scene.width * 0.43f,
        scene.y + scene.height * 0.48f,
    };
}

static Vector2 binding_pocket(Rectangle scene, float activation) {
    Vector2 center = receptor_center(scene);
    return (Vector2){
        center.x + 8.0f + 10.0f * activation,
        center.y - 4.0f,
    };
}

static Color wavelength_to_color(float wavelength_nm) {
    float red = 0.0f;
    float green = 0.0f;
    float blue = 0.0f;

    if (wavelength_nm < 440.0f) {
        red = -(wavelength_nm - 440.0f) / (440.0f - 380.0f);
        blue = 1.0f;
    } else if (wavelength_nm < 490.0f) {
        green = (wavelength_nm - 440.0f) / (490.0f - 440.0f);
        blue = 1.0f;
    } else if (wavelength_nm < 510.0f) {
        green = 1.0f;
        blue = -(wavelength_nm - 510.0f) / (510.0f - 490.0f);
    } else if (wavelength_nm < 580.0f) {
        red = (wavelength_nm - 510.0f) / (580.0f - 510.0f);
        green = 1.0f;
    } else if (wavelength_nm < 645.0f) {
        red = 1.0f;
        green = -(wavelength_nm - 645.0f) / (645.0f - 580.0f);
    } else {
        red = 1.0f;
    }

    float factor = 1.0f;
    if (wavelength_nm < 420.0f) {
        factor = 0.35f + 0.65f * (wavelength_nm - 380.0f) / 40.0f;
    } else if (wavelength_nm > 645.0f) {
        factor = 0.35f + 0.65f * (700.0f - wavelength_nm) / 55.0f;
    }

    red = powf(clamp01(red * factor), 0.8f);
    green = powf(clamp01(green * factor), 0.8f);
    blue = powf(clamp01(blue * factor), 0.8f);

    return (Color){
        (unsigned char)(red * 255.0f),
        (unsigned char)(green * 255.0f),
        (unsigned char)(blue * 255.0f),
        255,
    };
}

static float absorption_overlap(float wavelength_nm) {
    float distance = wavelength_nm - kLambdaPeak;
    float sigma = 55.0f;
    return expf(-(distance * distance) / (2.0f * sigma * sigma));
}

static const char *stage_title(Stage stage) {
    switch (stage) {
        case STAGE_READY:
            return "Ground state";
        case STAGE_ISOMERIZING:
            return "Photon capture";
        case STAGE_SIGNALING:
            return "Phototransduction";
        case STAGE_RECOVERY:
            return "Visual cycle reset";
        default:
            return "";
    }
}

static const char *stage_description(Stage stage) {
    switch (stage) {
        case STAGE_READY:
            return "11-cis-retinal sits in the opsin pocket, Schiff-base linked and ready for light.";
        case STAGE_ISOMERIZING:
            return "A captured photon drives retinal from 11-cis toward all-trans, flipping the receptor switch.";
        case STAGE_SIGNALING:
            return "Activated opsin engages transducin, lowers cGMP, and closes cation channels.";
        case STAGE_RECOVERY:
            return "Fresh 11-cis-retinal replaces all-trans-retinal and resets the receptor.";
        default:
            return "";
    }
}

static void reset_simulation(Simulation *sim) {
    sim->stage = STAGE_READY;
    sim->stage_time = 0.0f;
    sim->wavelength_nm = 500.0f;
    sim->activation_strength = 1.0f;
    sim->autoplay = false;
    sim->autoplay_timer = 0.0f;
    sim->photon_active = false;
    sim->photon_position = (Vector2){0.0f, 0.0f};
    sim->photon_velocity = (Vector2){kPhotonSpeed, 0.0f};
    sim->photon_radius = 9.0f;
    sim->flash_strength = 0.0f;
    sim->miss_strength = 0.0f;
    sim->chromophore_progress = 0.0f;
    sim->receptor_activation = 0.0f;
    sim->cascade_progress = 0.0f;
    sim->transducin_progress = 0.0f;
    sim->pde_progress = 0.0f;
    sim->cgmp_fraction = 1.0f;
    sim->channel_open = 1.0f;
    sim->membrane_mv = -40.0f;
    sim->slider_dragging = false;
    sim->camera_yaw = 0.85f;
    sim->camera_pitch = 0.38f;
    sim->camera_radius = 6.2f;
    sim->auto_spin = 0.0f;
    sim->help_visible = false;
    sim->model_target_ready = false;
    sim->model_target_width = 0;
    sim->model_target_height = 0;
}

static void ensure_model_target(Simulation *sim, int width, int height) {
    if (width < 1) {
        width = 1;
    }
    if (height < 1) {
        height = 1;
    }

    if (sim->model_target_ready &&
        sim->model_target_width == width &&
        sim->model_target_height == height) {
        return;
    }

    if (sim->model_target_ready) {
        UnloadRenderTexture(sim->model_target);
        sim->model_target_ready = false;
    }

    sim->model_target = LoadRenderTexture(width, height);
    SetTextureFilter(sim->model_target.texture, TEXTURE_FILTER_BILINEAR);
    sim->model_target_ready = true;
    sim->model_target_width = width;
    sim->model_target_height = height;
}

static void release_model_target(Simulation *sim) {
    if (!sim->model_target_ready) {
        return;
    }

    UnloadRenderTexture(sim->model_target);
    sim->model_target_ready = false;
    sim->model_target_width = 0;
    sim->model_target_height = 0;
}

static bool point_in(Rectangle rect, Vector2 point) {
    return CheckCollisionPointRec(point, rect);
}

static bool ui_button(Rectangle rect, const char *label, Color fill, Color hover_fill, Color stroke, Color text) {
    Vector2 mouse = GetMousePosition();
    bool hot = point_in(rect, mouse);

    DrawRectangleRounded(rect, 0.25f, 12, hot ? hover_fill : fill);
    DrawRectangleRoundedLinesEx(rect, 0.25f, 12, 2.0f, stroke);

    int font_size = 20;
    int text_width = MeasureText(label, font_size);
    DrawText(label,
             (int)(rect.x + rect.width * 0.5f - text_width * 0.5f),
             (int)(rect.y + rect.height * 0.5f - font_size * 0.5f),
             font_size,
             text);

    return hot && IsMouseButtonReleased(MOUSE_BUTTON_LEFT);
}

static void draw_wrapped_text(const char *text, Rectangle rect, int font_size, float line_spacing, Color color) {
    char line[512] = {0};
    char word[128] = {0};
    int line_length = 0;
    int word_length = 0;
    float y = rect.y;
    int length = (int)strlen(text);

    for (int i = 0; i <= length; ++i) {
        char c = text[i];
        bool flush_word = (c == ' ' || c == '\n' || c == '\0' || c == '\t');

        if (!flush_word && word_length < (int)sizeof(word) - 1) {
            word[word_length++] = c;
            word[word_length] = '\0';
            continue;
        }

        if (word_length > 0) {
            char candidate[512] = {0};
            if (line_length > 0) {
                snprintf(candidate, sizeof(candidate), "%s %s", line, word);
            } else {
                snprintf(candidate, sizeof(candidate), "%s", word);
            }

            if (line_length > 0 && MeasureText(candidate, font_size) > rect.width) {
                DrawText(line, (int)rect.x, (int)y, font_size, color);
                y += font_size + line_spacing;
                snprintf(line, sizeof(line), "%s", word);
                line_length = (int)strlen(line);
            } else {
                snprintf(line, sizeof(line), "%s", candidate);
                line_length = (int)strlen(line);
            }

            word[0] = '\0';
            word_length = 0;
        }

        if (c == '\n') {
            if (line_length > 0) {
                DrawText(line, (int)rect.x, (int)y, font_size, color);
                y += font_size + line_spacing;
            }
            line[0] = '\0';
            line_length = 0;
        }
    }

    if (line_length > 0 && y <= rect.y + rect.height) {
        DrawText(line, (int)rect.x, (int)y, font_size, color);
    }
}

static void draw_panel(Rectangle rect, Color fill, Color stroke) {
    DrawRectangleRounded(rect, 0.04f, 12, fill);
    DrawRectangleRoundedLinesEx(rect, 0.04f, 12, 2.0f, stroke);
}

static void launch_photon(Simulation *sim, Rectangle scene, Vector2 pocket) {
    if (sim->stage != STAGE_READY || sim->photon_active) {
        return;
    }

    sim->photon_active = true;
    sim->photon_position = (Vector2){scene.x + 36.0f, pocket.y};
    sim->photon_velocity = (Vector2){kPhotonSpeed, 0.0f};
    sim->photon_radius = 9.0f;
}

static void start_activation(Simulation *sim, float overlap) {
    sim->stage = STAGE_ISOMERIZING;
    sim->stage_time = 0.0f;
    sim->flash_strength = 1.0f;
    sim->activation_strength = clamp01(remap(overlap, 0.45f, 1.0f, 0.65f, 1.0f));
}

static Vector3 retinal_pose(int atom_index, float trans_progress) {
    Vector3 atom = kRetinalAllTrans[atom_index].position;

    Vector3 cis = atom;
    Vector3 hinge = kRetinalAllTrans[14].position;
    Vector3 axis = (Vector3){0.15f, 0.95f, 0.2f};

    if (atom_index >= 15) {
        cis = vec3_rotate_axis_angle(cis, hinge, axis, -1.05f);
        cis.z += 0.30f;
    }
    if (atom_index >= 17) {
        cis = vec3_rotate_axis_angle(cis, kRetinalAllTrans[16].position, (Vector3){0.0f, 0.0f, 1.0f}, -0.20f);
        cis.y -= 0.25f;
    }
    if (atom_index >= 12 && atom_index <= 14) {
        cis.z += 0.16f;
        cis.y += 0.10f * (float)(atom_index - 12);
    }

    return vec3_lerp(cis, atom, smooth01(trans_progress));
}

static Vector3 retinal_pose_normalized(int atom_index, float trans_progress) {
    Vector3 center = {0.53f, -0.01f, 0.02f};
    Vector3 posed = retinal_pose(atom_index, trans_progress);
    posed = vec3_sub(posed, center);
    return vec3_scale(posed, 0.42f);
}

static void draw_glow_circle(Vector2 center, float radius, Color color, int rings) {
    for (int i = rings; i > 0; --i) {
        float t = (float)i / (float)rings;
        DrawCircleV(center, radius * t, color_alpha(color, 0.06f + 0.12f * (1.0f - t)));
    }
}

static void draw_wavelength_slider(Rectangle rect, float wavelength_nm) {
    const int slices = 96;
    for (int i = 0; i < slices; ++i) {
        float t0 = (float)i / (float)slices;
        float t1 = (float)(i + 1) / (float)slices;
        float nm = lerpf(kLambdaMin, kLambdaMax, (t0 + t1) * 0.5f);
        Color sample = wavelength_to_color(nm);
        Rectangle segment = {
            rect.x + rect.width * t0,
            rect.y,
            rect.width * (t1 - t0) + 1.0f,
            rect.height,
        };
        DrawRectangleRec(segment, sample);
    }

    DrawRectangleRoundedLinesEx(rect, 0.45f, 12, 2.0f, color_alpha(RAYWHITE, 0.45f));

    float peak_t = (kLambdaPeak - kLambdaMin) / (kLambdaMax - kLambdaMin);
    float peak_x = rect.x + rect.width * peak_t;
    DrawLineEx((Vector2){peak_x, rect.y - 10.0f}, (Vector2){peak_x, rect.y + rect.height + 10.0f}, 2.0f, color_alpha((Color){118, 255, 205, 255}, 0.9f));
    DrawText("rod-like peak", (int)(peak_x - 48.0f), (int)(rect.y - 30.0f), 16, color_alpha((Color){118, 255, 205, 255}, 0.95f));

    float handle_t = (wavelength_nm - kLambdaMin) / (kLambdaMax - kLambdaMin);
    float handle_x = rect.x + rect.width * handle_t;
    DrawCircle((int)handle_x, (int)(rect.y + rect.height * 0.5f), 12.0f, RAYWHITE);
    DrawCircleLines((int)handle_x, (int)(rect.y + rect.height * 0.5f), 13.0f, color_alpha(BLACK, 0.45f));
}

static void update_slider(Simulation *sim, Rectangle rect) {
    Vector2 mouse = GetMousePosition();
    bool hovered = point_in((Rectangle){rect.x, rect.y - 10.0f, rect.width, rect.height + 20.0f}, mouse);

    if (IsMouseButtonPressed(MOUSE_BUTTON_LEFT) && hovered) {
        sim->slider_dragging = true;
    }
    if (!IsMouseButtonDown(MOUSE_BUTTON_LEFT)) {
        sim->slider_dragging = false;
    }
    if (sim->slider_dragging) {
        float t = clamp01((mouse.x - rect.x) / rect.width);
        sim->wavelength_nm = lerpf(kLambdaMin, kLambdaMax, t);
    }

    float wheel = GetMouseWheelMove();
    if (hovered && fabsf(wheel) > 0.0f) {
        sim->wavelength_nm = clampf(sim->wavelength_nm + wheel * 6.0f, kLambdaMin, kLambdaMax);
    }
}

static void update_model_camera(Simulation *sim, Rectangle rect, float delta) {
    Vector2 mouse = GetMousePosition();
    bool hovered = point_in(rect, mouse);
    if (hovered && IsMouseButtonDown(MOUSE_BUTTON_RIGHT)) {
        Vector2 delta_mouse = GetMouseDelta();
        sim->camera_yaw -= delta_mouse.x * 0.006f;
        sim->camera_pitch = clampf(sim->camera_pitch - delta_mouse.y * 0.004f, -0.35f, 1.15f);
    } else {
        sim->auto_spin += delta * 0.22f;
        sim->camera_yaw += delta * 0.06f;
    }

    if (hovered) {
        float wheel = GetMouseWheelMove();
        if (fabsf(wheel) > 0.0f) {
            sim->camera_radius = clampf(sim->camera_radius - wheel * 0.35f, 4.2f, 8.8f);
        }
    }
}

static void update_stage(Simulation *sim, float delta) {
    sim->stage_time += delta;
    sim->flash_strength = fmaxf(0.0f, sim->flash_strength - delta * 1.2f);
    sim->miss_strength = fmaxf(0.0f, sim->miss_strength - delta * 1.0f);

    switch (sim->stage) {
        case STAGE_READY:
            sim->chromophore_progress = 0.0f;
            sim->receptor_activation = 0.0f;
            sim->cascade_progress = 0.0f;
            sim->transducin_progress = 0.0f;
            sim->pde_progress = 0.0f;
            sim->cgmp_fraction = 1.0f;
            sim->channel_open = 1.0f;
            sim->membrane_mv = -40.0f;
            sim->stage_time = 0.0f;
            break;

        case STAGE_ISOMERIZING: {
            float t = smooth01(sim->stage_time / 0.85f);
            sim->chromophore_progress = t;
            sim->receptor_activation = t * sim->activation_strength;
            sim->cascade_progress = t * 0.18f;
            sim->transducin_progress = t * 0.10f;
            sim->pde_progress = t * 0.05f;
            sim->cgmp_fraction = lerpf(1.0f, 0.88f, t);
            sim->channel_open = lerpf(1.0f, 0.85f, t);
            sim->membrane_mv = lerpf(-40.0f, -46.0f, t);

            if (sim->stage_time >= 0.85f) {
                sim->stage = STAGE_SIGNALING;
                sim->stage_time = 0.0f;
            }
        } break;

        case STAGE_SIGNALING: {
            float t = ease_out_cubic(sim->stage_time / 2.8f);
            sim->chromophore_progress = 1.0f;
            sim->receptor_activation = sim->activation_strength;
            sim->cascade_progress = t;
            sim->transducin_progress = smooth01(t);
            sim->pde_progress = smooth01(remap(t, 0.15f, 1.0f, 0.0f, 1.0f));
            sim->cgmp_fraction = lerpf(1.0f, 0.14f, t);
            sim->channel_open = lerpf(1.0f, 0.08f, t);
            sim->membrane_mv = lerpf(-40.0f, -68.0f, t);

            if (sim->stage_time >= 2.8f) {
                sim->stage = STAGE_RECOVERY;
                sim->stage_time = 0.0f;
            }
        } break;

        case STAGE_RECOVERY: {
            float t = smooth01(sim->stage_time / 2.5f);
            sim->chromophore_progress = 1.0f - t;
            sim->receptor_activation = lerpf(sim->activation_strength, 0.0f, t);
            sim->cascade_progress = 1.0f - t;
            sim->transducin_progress = 1.0f - t;
            sim->pde_progress = 1.0f - t;
            sim->cgmp_fraction = lerpf(0.14f, 1.0f, t);
            sim->channel_open = lerpf(0.08f, 1.0f, t);
            sim->membrane_mv = lerpf(-68.0f, -40.0f, t);

            if (sim->stage_time >= 2.5f) {
                sim->stage = STAGE_READY;
                sim->stage_time = 0.0f;
            }
        } break;
    }
}

static void update_photon(Simulation *sim, Rectangle scene, Vector2 pocket, float delta) {
    if (!sim->photon_active) {
        return;
    }

    sim->photon_position.x += sim->photon_velocity.x * delta;
    sim->photon_position.y += sim->photon_velocity.y * delta;

    float dx = sim->photon_position.x - pocket.x;
    float dy = sim->photon_position.y - pocket.y;
    float distance_sq = dx * dx + dy * dy;
    float reach = 22.0f * 22.0f;

    if (sim->stage == STAGE_READY && distance_sq <= reach) {
        float overlap = absorption_overlap(sim->wavelength_nm);
        if (overlap >= 0.45f) {
            start_activation(sim, overlap);
            sim->photon_active = false;
            return;
        }
        sim->miss_strength = 1.0f;
    }

    if (sim->photon_position.x > scene.x + scene.width + 48.0f) {
        sim->photon_active = false;
    }
}

static void update_inputs(Simulation *sim, Layout layout, Vector2 pocket) {
    if (IsKeyPressed(KEY_SPACE)) {
        launch_photon(sim, layout.scene, pocket);
    }
    if (IsKeyPressed(KEY_R)) {
        bool autoplay = sim->autoplay;
        bool help_visible = sim->help_visible;
        reset_simulation(sim);
        sim->autoplay = autoplay;
        sim->help_visible = help_visible;
    }
    if (IsKeyPressed(KEY_A)) {
        sim->autoplay = !sim->autoplay;
    }
    if (IsKeyPressed(KEY_H)) {
        sim->help_visible = !sim->help_visible;
    }
    if (IsKeyPressed(KEY_LEFT)) {
        sim->wavelength_nm = clampf(sim->wavelength_nm - 4.0f, kLambdaMin, kLambdaMax);
    }
    if (IsKeyPressed(KEY_RIGHT)) {
        sim->wavelength_nm = clampf(sim->wavelength_nm + 4.0f, kLambdaMin, kLambdaMax);
    }

    if (ui_button(layout.fire_button, "Fire Photon", (Color){23, 51, 90, 255}, (Color){33, 70, 121, 255}, color_alpha(RAYWHITE, 0.18f), RAYWHITE)) {
        launch_photon(sim, layout.scene, pocket);
    }

    const char *auto_label = sim->autoplay ? "Autoplay: On" : "Autoplay: Off";
    if (ui_button(layout.auto_button, auto_label, (Color){24, 64, 68, 255}, (Color){34, 86, 90, 255}, color_alpha(RAYWHITE, 0.18f), RAYWHITE)) {
        sim->autoplay = !sim->autoplay;
    }
    if (ui_button(layout.reset_button, "Reset Cycle", (Color){67, 34, 56, 255}, (Color){95, 49, 79, 255}, color_alpha(RAYWHITE, 0.18f), RAYWHITE)) {
        bool autoplay = sim->autoplay;
        bool help_visible = sim->help_visible;
        reset_simulation(sim);
        sim->autoplay = autoplay;
        sim->help_visible = help_visible;
    }
    if (ui_button(layout.help_button, sim->help_visible ? "Hide Help" : "Show Help", (Color){74, 62, 24, 255}, (Color){106, 88, 34, 255}, color_alpha(RAYWHITE, 0.18f), RAYWHITE)) {
        sim->help_visible = !sim->help_visible;
    }

    update_slider(sim, layout.slider);
}

static void update_autoplay(Simulation *sim, Rectangle scene, Vector2 pocket, float delta) {
    if (!sim->autoplay) {
        sim->autoplay_timer = 0.0f;
        return;
    }

    sim->autoplay_timer += delta;
    if (sim->stage == STAGE_READY && !sim->photon_active && sim->autoplay_timer >= 1.2f) {
        sim->autoplay_timer = 0.0f;
        launch_photon(sim, scene, pocket);
    }
}

static void draw_header(Rectangle rect) {
    draw_panel(rect, color_alpha((Color){9, 19, 33, 255}, 0.76f), color_alpha((Color){146, 228, 255, 255}, 0.28f));

    DrawText("Opsin Photoreception Lab", (int)(rect.x + 26.0f), (int)(rect.y + 18.0f), 34, RAYWHITE);
    DrawText("A source-driven raylib simulation of retinal isomerization, GPCR activation, and phototransduction.", (int)(rect.x + 28.0f), (int)(rect.y + 58.0f), 18, color_alpha((Color){207, 230, 242, 255}, 0.86f));
}

static void draw_membrane(Rectangle scene) {
    float y = scene.y + scene.height * 0.5f;
    Rectangle upper = {scene.x + 18.0f, y - 118.0f, scene.width - 36.0f, 58.0f};
    Rectangle lower = {scene.x + 18.0f, y + 60.0f, scene.width - 36.0f, 58.0f};
    DrawRectangleRounded(upper, 0.4f, 16, color_alpha((Color){34, 117, 133, 255}, 0.34f));
    DrawRectangleRounded(lower, 0.4f, 16, color_alpha((Color){34, 117, 133, 255}, 0.34f));

    for (int i = 0; i < 22; ++i) {
        float t = (float)i / 21.0f;
        float x = lerpf(upper.x + 24.0f, upper.x + upper.width - 24.0f, t);
        DrawCircle((int)x, (int)(upper.y + upper.height * 0.5f), 8.0f, color_alpha((Color){76, 220, 233, 255}, 0.8f));
        DrawCircle((int)x, (int)(lower.y + lower.height * 0.5f), 8.0f, color_alpha((Color){76, 220, 233, 255}, 0.8f));
    }

    DrawText("extracellular space", (int)(scene.x + 28.0f), (int)(scene.y + 22.0f), 18, color_alpha((Color){185, 232, 255, 255}, 0.78f));
    DrawText("membrane bilayer", (int)(scene.x + 28.0f), (int)(y - 16.0f), 18, color_alpha((Color){106, 222, 220, 255}, 0.9f));
    DrawText("cytoplasm", (int)(scene.x + 28.0f), (int)(scene.y + scene.height - 44.0f), 18, color_alpha((Color){185, 232, 255, 255}, 0.78f));
}

static void draw_helix(Vector2 center, float width, float height, Color color, float activation, int index) {
    Rectangle helix = {center.x - width * 0.5f, center.y - height * 0.5f, width, height};
    DrawRectangleRounded(helix, 0.48f, 12, color);
    DrawRectangleRoundedLinesEx(helix, 0.48f, 12, 2.0f, color_alpha(RAYWHITE, 0.13f + 0.12f * activation));

    for (int stripe = 0; stripe < 7; ++stripe) {
        float y = helix.y + 10.0f + stripe * ((helix.height - 20.0f) / 6.0f);
        DrawLineEx((Vector2){helix.x + 5.0f, y}, (Vector2){helix.x + helix.width - 5.0f, y}, 1.6f, color_alpha(RAYWHITE, 0.08f));
    }

    DrawText(TextFormat("TM%d", index), (int)(helix.x - 4.0f), (int)(helix.y - 24.0f), 16, color_alpha((Color){212, 235, 245, 255}, 0.75f));
}

static Vector2 draw_receptor(Rectangle scene, const Simulation *sim) {
    Vector2 center = receptor_center(scene);
    float helix_w = 28.0f;
    float helix_h = 190.0f;
    float spacing = 34.0f;
    float open_shift = 32.0f * sim->receptor_activation;
    Color helix_base = (Color){42, 160, 174, 255};
    Color helix_hot = (Color){122, 230, 194, 255};

    for (int i = 0; i < 7; ++i) {
        float row = (float)i - 3.0f;
        Vector2 pos = {
            center.x + row * spacing,
            center.y + ((i % 2 == 0) ? -14.0f : 14.0f)
        };
        if (i == 5) {
            pos.x += open_shift;
            pos.y += 8.0f * sim->receptor_activation;
        }
        if (i == 6) {
            pos.x += 8.0f * sim->receptor_activation;
        }
        Color helix_color = ColorLerp(helix_base, helix_hot, sim->receptor_activation * (0.32f + (float)i / 10.0f));
        draw_helix(pos, helix_w, helix_h, helix_color, sim->receptor_activation, i + 1);
    }

    Vector2 pocket = binding_pocket(scene, sim->receptor_activation);
    draw_glow_circle(pocket, 36.0f + sim->flash_strength * 20.0f, color_alpha((Color){251, 189, 58, 255}, 0.45f + 0.5f * sim->flash_strength), 6);
    DrawCircleV(pocket, 14.0f, color_alpha((Color){18, 39, 59, 255}, 0.95f));
    DrawText("Lys-Schiff base", (int)(center.x + 90.0f), (int)(center.y - 100.0f), 18, color_alpha((Color){255, 204, 118, 255}, 0.9f));
    DrawLineEx((Vector2){center.x + 86.0f, center.y - 76.0f}, (Vector2){pocket.x + 12.0f, pocket.y - 4.0f}, 2.0f, color_alpha((Color){255, 204, 118, 255}, 0.8f));

    return pocket;
}

static Vector2 retinal_point_2d(int index, float trans_progress, Vector2 pocket) {
    static const Vector2 cis_points[] = {
        {-62.0f,  4.0f},
        {-52.0f, -18.0f},
        {-34.0f, -8.0f},
        {-16.0f,  6.0f},
        {  4.0f, 10.0f},
        { 20.0f, -4.0f},
        { 36.0f, -18.0f},
        { 54.0f, -12.0f},
        { 70.0f, -6.0f},
    };
    static const Vector2 trans_points[] = {
        {-62.0f,  1.0f},
        {-46.0f, -2.0f},
        {-30.0f,  0.0f},
        {-14.0f, -2.0f},
        {  2.0f,  0.0f},
        { 18.0f, -2.0f},
        { 34.0f,  0.0f},
        { 52.0f, -2.0f},
        { 70.0f,  0.0f},
    };
    Vector2 point = vec2_lerp(cis_points[index], trans_points[index], smooth01(trans_progress));
    point.x += pocket.x;
    point.y += pocket.y;
    return point;
}

static void draw_retinal_2d(Vector2 pocket, float trans_progress) {
    const int point_count = 9;
    Vector2 points[point_count];
    for (int i = 0; i < point_count; ++i) {
        points[i] = retinal_point_2d(i, trans_progress, pocket);
    }

    Color bond = (Color){255, 191, 88, 255};
    for (int i = 0; i < point_count - 1; ++i) {
        DrawLineEx(points[i], points[i + 1], 4.0f, color_alpha(bond, 0.92f));
        if (i == 1 || i == 3 || i == 5) {
            Vector2 delta = {points[i + 1].x - points[i].x, points[i + 1].y - points[i].y};
            float length = sqrtf(delta.x * delta.x + delta.y * delta.y);
            if (length > 0.01f) {
                Vector2 normal = {-delta.y / length, delta.x / length};
                Vector2 offset = {normal.x * 3.2f, normal.y * 3.2f};
                DrawLineEx((Vector2){points[i].x + offset.x, points[i].y + offset.y},
                           (Vector2){points[i + 1].x + offset.x, points[i + 1].y + offset.y},
                           2.0f,
                           color_alpha((Color){255, 231, 160, 255}, 0.84f));
            }
        }
    }

    for (int i = 0; i < point_count; ++i) {
        DrawCircleV(points[i], i == point_count - 1 ? 5.5f : 4.4f, i == point_count - 1 ? (Color){255, 123, 88, 255} : (Color){255, 212, 126, 255});
    }
}

static void draw_channel(Rectangle scene, const Simulation *sim) {
    Vector2 base = {
        scene.x + scene.width * 0.78f,
        scene.y + scene.height * 0.53f,
    };
    Rectangle outer = {base.x - 36.0f, base.y - 92.0f, 72.0f, 184.0f};
    DrawRectangleRounded(outer, 0.48f, 12, color_alpha((Color){36, 78, 105, 255}, 0.72f));
    DrawRectangleRoundedLinesEx(outer, 0.48f, 12, 2.0f, color_alpha((Color){145, 220, 242, 255}, 0.32f));

    float gate_gap = lerpf(22.0f, 4.0f, 1.0f - sim->channel_open);
    Rectangle left_gate = {base.x - gate_gap - 12.0f, base.y - 74.0f, 18.0f, 148.0f};
    Rectangle right_gate = {base.x + gate_gap - 6.0f, base.y - 74.0f, 18.0f, 148.0f};
    DrawRectangleRounded(left_gate, 0.45f, 8, color_alpha((Color){113, 234, 245, 255}, 0.84f));
    DrawRectangleRounded(right_gate, 0.45f, 8, color_alpha((Color){113, 234, 245, 255}, 0.84f));

    DrawText("cation channel", (int)(base.x - 54.0f), (int)(base.y - 126.0f), 18, color_alpha((Color){210, 237, 246, 255}, 0.84f));

    if (sim->channel_open > 0.15f) {
        for (int i = 0; i < 6; ++i) {
            float travel = fmodf((float)GetTime() * 70.0f + (float)i * 28.0f, 176.0f);
            Vector2 ion = {base.x, base.y - 88.0f + travel};
            DrawCircleV(ion, 4.5f, color_alpha((Color){253, 238, 162, 255}, 0.78f * sim->channel_open));
        }
    }
}

static void draw_cascade(Rectangle scene, const Simulation *sim, Vector2 receptor_base) {
    Vector2 g = {receptor_base.x - 14.0f + sim->receptor_activation * 18.0f, receptor_base.y + 162.0f};
    Vector2 pde = {receptor_base.x + 188.0f, receptor_base.y + 170.0f};

    draw_glow_circle(g, 22.0f + sim->transducin_progress * 12.0f, color_alpha((Color){122, 219, 255, 255}, 0.18f + 0.25f * sim->transducin_progress), 5);
    DrawCircleV(g, 16.0f, color_alpha((Color){61, 148, 199, 255}, 0.92f));
    DrawText("transducin", (int)(g.x - 42.0f), (int)(g.y - 42.0f), 17, color_alpha((Color){204, 233, 246, 255}, 0.88f));

    draw_glow_circle(pde, 18.0f + sim->pde_progress * 10.0f, color_alpha((Color){240, 141, 117, 255}, 0.15f + 0.22f * sim->pde_progress), 5);
    DrawCircleV(pde, 15.0f, color_alpha((Color){200, 94, 83, 255}, 0.92f));
    DrawText("PDE", (int)(pde.x - 16.0f), (int)(pde.y - 40.0f), 17, color_alpha((Color){233, 231, 245, 255}, 0.88f));

    Vector2 arrow1_start = {receptor_base.x + 30.0f + 12.0f * sim->receptor_activation, receptor_base.y + 110.0f};
    Vector2 arrow1_end = {g.x, g.y - 22.0f};
    Vector2 arrow2_start = {g.x + 18.0f, g.y};
    Vector2 arrow2_end = {pde.x - 22.0f, pde.y};

    DrawLineBezier(arrow1_start, arrow1_end, 4.0f, color_alpha((Color){124, 220, 255, 255}, 0.22f + 0.72f * sim->transducin_progress));
    DrawLineBezier(arrow2_start, arrow2_end, 4.0f, color_alpha((Color){255, 166, 140, 255}, 0.18f + 0.70f * sim->pde_progress));

    Rectangle cgmp_bar = {scene.x + scene.width * 0.63f, scene.y + scene.height - 86.0f, 180.0f, 16.0f};
    DrawText("cGMP", (int)cgmp_bar.x, (int)(cgmp_bar.y - 22.0f), 18, color_alpha((Color){214, 236, 245, 255}, 0.86f));
    DrawRectangleRounded(cgmp_bar, 0.45f, 8, color_alpha((Color){28, 47, 69, 255}, 0.92f));
    Rectangle fill = cgmp_bar;
    fill.width *= sim->cgmp_fraction;
    DrawRectangleRounded(fill, 0.45f, 8, color_alpha((Color){122, 255, 220, 255}, 0.95f));

    DrawText(TextFormat("%0.0f mV", sim->membrane_mv), (int)(cgmp_bar.x + cgmp_bar.width + 32.0f), (int)(cgmp_bar.y - 6.0f), 24, color_alpha((Color){252, 212, 131, 255}, 0.95f));
}

static void draw_photon(const Simulation *sim) {
    if (!sim->photon_active) {
        return;
    }

    Color photon_color = wavelength_to_color(sim->wavelength_nm);
    Vector2 tail = {sim->photon_position.x - 62.0f, sim->photon_position.y};
    DrawLineEx(tail, sim->photon_position, 6.0f, color_alpha(photon_color, 0.64f));
    draw_glow_circle(sim->photon_position, 20.0f, color_alpha(photon_color, 0.44f), 5);
    DrawCircleV(sim->photon_position, sim->photon_radius, photon_color);
}

static void draw_help_overlay(Rectangle scene) {
    Rectangle help = {scene.x + 26.0f, scene.y + 74.0f, 360.0f, 158.0f};
    DrawRectangleRounded(help, 0.08f, 10, color_alpha((Color){7, 14, 24, 255}, 0.82f));
    DrawRectangleRoundedLinesEx(help, 0.08f, 10, 2.0f, color_alpha((Color){111, 205, 244, 255}, 0.30f));

    DrawText("Controls", (int)(help.x + 18.0f), (int)(help.y + 12.0f), 22, RAYWHITE);
    DrawText("SPACE or Fire Photon: send a photon at the pocket", (int)(help.x + 18.0f), (int)(help.y + 44.0f), 18, color_alpha((Color){214, 236, 245, 255}, 0.88f));
    DrawText("Drag or scroll the spectrum slider to retune wavelength", (int)(help.x + 18.0f), (int)(help.y + 68.0f), 18, color_alpha((Color){214, 236, 245, 255}, 0.88f));
    DrawText("A toggles autoplay, R resets, H hides this panel", (int)(help.x + 18.0f), (int)(help.y + 92.0f), 18, color_alpha((Color){214, 236, 245, 255}, 0.88f));
    DrawText("Right-drag the 3D molecule to orbit the PubChem conformer", (int)(help.x + 18.0f), (int)(help.y + 116.0f), 18, color_alpha((Color){214, 236, 245, 255}, 0.88f));
}

static void draw_scene(Rectangle scene, const Simulation *sim) {
    draw_panel(scene, color_alpha((Color){9, 18, 31, 255}, 0.86f), color_alpha((Color){112, 203, 241, 255}, 0.24f));
    draw_membrane(scene);

    Vector2 pocket = draw_receptor(scene, sim);
    draw_retinal_2d(pocket, sim->chromophore_progress);
    draw_channel(scene, sim);
    draw_cascade(scene, sim, receptor_center(scene));
    draw_photon(sim);

    float overlap = absorption_overlap(sim->wavelength_nm);
    Color spectral = wavelength_to_color(sim->wavelength_nm);
    DrawText(TextFormat("Spectral overlap: %.0f nm | %d%%", sim->wavelength_nm, (int)(overlap * 100.0f)),
             (int)(scene.x + scene.width - 480.0f),
             (int)(scene.y + 24.0f),
             20,
             spectral);
    DrawText("Animal opsin GPCR  |  retinal: 11-cis -> all-trans", (int)(scene.x + 24.0f), (int)(scene.y + scene.height - 78.0f), 18, color_alpha((Color){229, 242, 247, 255}, 0.92f));

    if (sim->flash_strength > 0.01f) {
        DrawText("Photon absorbed: retinal isomerizes", (int)(pocket.x - 104.0f), (int)(pocket.y - 62.0f), 20, color_alpha((Color){255, 225, 159, 255}, 0.8f + 0.2f * sim->flash_strength));
    } else if (sim->miss_strength > 0.01f) {
        DrawText("Off-peak photon passes through the pocket", (int)(scene.x + 24.0f), (int)(scene.y + 54.0f), 20, color_alpha((Color){255, 177, 143, 255}, 0.84f));
    }
}

static Color atom_color(char element) {
    return element == 'O' ? (Color){255, 121, 98, 255} : (Color){255, 208, 112, 255};
}

static float atom_radius(char element) {
    return element == 'O' ? 0.17f : 0.15f;
}

static void draw_bond(Vector3 a, Vector3 b, int order, Color color) {
    Vector3 direction = vec3_sub(b, a);
    float length = vec3_length(direction);
    if (length < 0.0001f) {
        return;
    }

    Vector3 tangent = vec3_normalize(direction);
    Vector3 up = fabsf(tangent.y) < 0.9f ? (Vector3){0.0f, 1.0f, 0.0f} : (Vector3){1.0f, 0.0f, 0.0f};
    Vector3 normal = vec3_normalize(vec3_cross(tangent, up));
    if (vec3_length(normal) < 0.0001f) {
        normal = (Vector3){0.0f, 0.0f, 1.0f};
    }

    float offset_distance = order == 2 ? 0.05f : 0.0f;
    int segments = order == 2 ? 2 : 1;
    for (int i = 0; i < segments; ++i) {
        float sign = order == 2 ? (i == 0 ? -1.0f : 1.0f) : 0.0f;
        Vector3 offset = vec3_scale(normal, sign * offset_distance);
        DrawCylinderEx(vec3_add(a, offset), vec3_add(b, offset), 0.045f, 0.045f, 8, color_alpha(color, 0.88f));
    }
}

static void draw_model(Rectangle rect, Simulation *sim) {
    draw_panel(rect, color_alpha((Color){11, 22, 37, 255}, 0.86f), color_alpha((Color){118, 255, 205, 255}, 0.24f));
    DrawText("Retinal conformer", (int)(rect.x + 20.0f), (int)(rect.y + 18.0f), 28, RAYWHITE);
    draw_wrapped_text("PubChem CID 638015 retinal scaffold, shown as a conceptual 11-cis bend morphing to the sourced all-trans form.",
                      (Rectangle){rect.x + 20.0f, rect.y + 54.0f, rect.width - 40.0f, 50.0f},
                      17,
                      4.0f,
                      color_alpha((Color){215, 236, 247, 255}, 0.86f));

    Rectangle viewport = {rect.x + 10.0f, rect.y + 96.0f, rect.width - 20.0f, rect.height - 150.0f};
    ensure_model_target(sim, (int)viewport.width, (int)viewport.height);

    Camera3D camera = {0};
    float cp = cosf(sim->camera_pitch);
    camera.position = (Vector3){
        cosf(sim->camera_yaw) * cp * sim->camera_radius,
        sinf(sim->camera_pitch) * sim->camera_radius,
        sinf(sim->camera_yaw) * cp * sim->camera_radius,
    };
    camera.target = (Vector3){0.0f, 0.0f, 0.0f};
    camera.up = (Vector3){0.0f, 1.0f, 0.0f};
    camera.fovy = 34.0f;
    camera.projection = CAMERA_PERSPECTIVE;

    BeginTextureMode(sim->model_target);
    ClearBackground((Color){8, 18, 30, 255});
    BeginMode3D(camera);

    DrawGrid(10, 0.75f);

    const int atom_count = (int)(sizeof(kRetinalAllTrans) / sizeof(kRetinalAllTrans[0]));
    const int bond_count = (int)(sizeof(kRetinalBonds) / sizeof(kRetinalBonds[0]));

    Vector3 atoms[atom_count];
    for (int i = 0; i < atom_count; ++i) {
        atoms[i] = retinal_pose_normalized(i, sim->chromophore_progress);
    }

    for (int i = 0; i < bond_count; ++i) {
        RetinalBond bond = kRetinalBonds[i];
        draw_bond(atoms[bond.a], atoms[bond.b], bond.order, bond.order == 2 ? (Color){255, 237, 168, 255} : (Color){137, 210, 233, 255});
    }

    for (int i = 0; i < atom_count; ++i) {
        DrawSphere(atoms[i], atom_radius(kRetinalAllTrans[i].element), atom_color(kRetinalAllTrans[i].element));
    }

    EndMode3D();
    EndTextureMode();

    DrawTexturePro(sim->model_target.texture,
                   (Rectangle){0.0f, 0.0f, (float)sim->model_target.texture.width, -(float)sim->model_target.texture.height},
                   viewport,
                   (Vector2){0.0f, 0.0f},
                   0.0f,
                   RAYWHITE);

    DrawText(TextFormat("C20H28O  |  retinal state: %s", sim->chromophore_progress < 0.5f ? "11-cis biased" : "all-trans biased"),
             (int)(rect.x + 20.0f),
             (int)(rect.y + rect.height - 42.0f),
             20,
             color_alpha((Color){255, 220, 146, 255}, 0.92f));
}

static void draw_footer(Rectangle rect, Rectangle slider, const Simulation *sim) {
    draw_panel(rect, color_alpha((Color){8, 17, 31, 255}, 0.82f), color_alpha((Color){144, 216, 250, 255}, 0.24f));
    DrawText(stage_title(sim->stage), (int)(rect.x + rect.width - 390.0f), (int)(rect.y + 26.0f), 30, RAYWHITE);
    draw_wrapped_text(stage_description(sim->stage),
                      (Rectangle){rect.x + rect.width - 390.0f, rect.y + 62.0f, 360.0f, 60.0f},
                      18,
                      4.0f,
                      color_alpha((Color){214, 236, 245, 255}, 0.86f));

    DrawText("Spectrum (380-700 nm)", (int)(rect.x + 24.0f), (int)(rect.y + 118.0f), 18, color_alpha((Color){220, 236, 247, 255}, 0.88f));
    DrawText(TextFormat("Current: %.0f nm", sim->wavelength_nm), (int)(rect.x + rect.width - 190.0f), (int)(rect.y + 118.0f), 18, wavelength_to_color(sim->wavelength_nm));
    draw_wavelength_slider(slider, sim->wavelength_nm);
}

int run_opsin_simulation(void) {
    SetConfigFlags(FLAG_MSAA_4X_HINT | FLAG_WINDOW_RESIZABLE);
    InitWindow(1600, 950, "Opsin Photoreception Lab");
    SetTargetFPS(60);

    Simulation sim;
    reset_simulation(&sim);

    while (!WindowShouldClose()) {
        float delta = GetFrameTime();
        int width = GetScreenWidth();
        int height = GetScreenHeight();
        Layout layout = make_layout(width, height);
        Vector2 pocket = binding_pocket(layout.scene, sim.receptor_activation);

        update_inputs(&sim, layout, pocket);
        update_autoplay(&sim, layout.scene, pocket, delta);
        update_stage(&sim, delta);
        pocket = binding_pocket(layout.scene, sim.receptor_activation);
        update_photon(&sim, layout.scene, pocket, delta);
        update_model_camera(&sim, layout.model, delta);

        BeginDrawing();
        ClearBackground((Color){3, 9, 18, 255});

        DrawRectangleGradientV(0, 0, width, height, (Color){12, 29, 49, 255}, (Color){2, 8, 18, 255});
        DrawCircleGradient(width - 180, 120, 220.0f, color_alpha((Color){28, 124, 128, 255}, 0.25f), color_alpha(BLACK, 0.0f));
        DrawCircleGradient(180, height - 90, 260.0f, color_alpha((Color){86, 34, 76, 255}, 0.20f), color_alpha(BLACK, 0.0f));

        draw_header(layout.header);
        draw_scene(layout.scene, &sim);
        draw_model(layout.model, &sim);
        draw_footer(layout.footer, layout.slider, &sim);

        if (sim.help_visible) {
            draw_help_overlay(layout.scene);
        }

        EndDrawing();
    }

    release_model_target(&sim);
    CloseWindow();
    return 0;
}
